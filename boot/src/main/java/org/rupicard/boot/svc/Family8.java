package org.rupicard.boot.svc;

import htsjdk.samtools.util.BlockCompressedOutputStream;
import htsjdk.samtools.util.BlockCompressedStreamConstants;
import java.io.ByteArrayOutputStream;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.TimeUnit;
import org.rupicard.boot.Effects;
import org.rupicard.boot.Family;
import org.rupicard.boot.Handles;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;

/** Only heap copies of complete blocks reach workers. All files and handles stay on the caller. */
public final class Family8 implements Family {
    private static final int BLOCK = BlockCompressedStreamConstants.DEFAULT_UNCOMPRESSED_BLOCK_SIZE;

    private static final class Compressor {
        final ByteArrayOutputStream buffer = new ByteArrayOutputStream();
        final BlockCompressedOutputStream writer;

        Compressor(final int level) throws Stock.Raised {
            writer = Stock.call(() -> new BlockCompressedOutputStream(
                    buffer, (Path) null, level, BlockCompressedOutputStream.getDefaultDeflaterFactory()));
        }

        byte[] compress(final byte[] raw) throws Stock.Raised {
            buffer.reset();
            Stock.run(() -> {
                writer.write(raw);
                writer.flush();
            });
            return buffer.toByteArray();
        }
    }

    private record Job(Compressor compressor, Future<byte[]> result) {}

    private static final class Stream {
        final int level;
        final Compressor first;
        final ArrayDeque<Job> jobs = new ArrayDeque<>(2);
        Compressor second;
        ExecutorService pool;
        int width;

        Stream(final int level) throws Stock.Raised {
            this.level = level;
            first = new Compressor(level);
        }

        void requireEmpty() {
            if (!jobs.isEmpty()) throw new ProtocolError("undrained BGZF stream");
        }

        // At most one future per compressor, including completed results.
        // Observe the oldest result (or throwable) before reusing its writer.
        void exchange(final int lanes, final byte[] raw, final Out out) throws Stock.Raised {
            if (lanes < 1 || lanes > 2 || (pool != null && width != lanes)) {
                throw new ProtocolError("invalid BGZF worker count");
            }
            if (pool == null) {
                width = lanes;
                if (lanes == 2) second = new Compressor(level);
                pool = Executors.newFixedThreadPool(lanes, task -> {
                    final Thread worker = new Thread(task, "BGZF compression");
                    worker.setDaemon(true);
                    return worker;
                });
            }
            final Compressor free;
            if (jobs.size() == width) free = take(out);
            else if (jobs.isEmpty() || jobs.getFirst().compressor != first) free = first;
            else free = second;
            jobs.addLast(new Job(free, pool.submit(() -> free.compress(raw))));
        }

        Compressor take(final Out out) throws Stock.Raised {
            if (jobs.isEmpty()) throw new ProtocolError("empty BGZF queue");
            final Job job = jobs.removeFirst();
            try {
                out.bytes(job.result.get());
            } catch (final InterruptedException e) {
                Thread.currentThread().interrupt();
                throw ProtocolError.of("interrupted BGZF wait", e);
            } catch (final ExecutionException e) {
                if (e.getCause() instanceof Stock.Raised raised) throw raised;
                throw ProtocolError.of("BGZF worker failed", e.getCause());
            }
            return job.compressor;
        }

        void stop() {
            if (pool == null) return;
            pool.shutdown();
            // Workers do no I/O, wait on no other job and never publish to a
            // blocking queue. An abandoned result need not be consumed.
            boolean interrupted = false;
            while (!pool.isTerminated()) {
                try {
                    pool.awaitTermination(1, TimeUnit.SECONDS);
                } catch (final InterruptedException e) {
                    interrupted = true;
                }
            }
            jobs.clear();
            if (interrupted) Thread.currentThread().interrupt();
        }
    }

    @Override
    public int call(final int op, final long handle, final In in, final Out out) throws Stock.Raised {
        switch (op) {
            case 0: {
                final int level = in.i32();
                in.end();
                if (handle != 0 || level < 0 || level > 9 || level == 1 || level == 2) {
                    throw new ProtocolError("invalid BGZF open");
                }
                out.i64(Handles.put(new Stream(level)));
                return Status.OK;
            }
            case 1: {
                final Stream stream = Handles.get(handle, Stream.class);
                stream.requireEmpty();
                if (in.remaining() == 0 || in.remaining() > 8 * BLOCK) {
                    throw new ProtocolError("invalid BGZF batch");
                }
                out.bytes(stream.first.compress(in.rest()));
                return Status.OK;
            }
            case 2: {
                in.end();
                final Stream stream = Handles.get(handle, Stream.class);
                stream.requireEmpty();
                stream.stop();
                Stock.run(() -> stream.first.writer.close(false));
                if (stream.second != null) Stock.run(() -> stream.second.writer.close(false));
                return Status.OK;
            }
            case 3: {
                final int lanes = in.i32();
                if (in.remaining() != BLOCK) throw new ProtocolError("expected one full BGZF block");
                Handles.get(handle, Stream.class).exchange(lanes, in.rest(), out);
                return Status.OK;
            }
            case 4:
                in.end();
                Handles.get(handle, Stream.class).take(out);
                return Status.OK;
            case 5:
                in.end();
                Handles.get(handle, Stream.class).stop();
                return Status.OK;
            default:
                throw new ProtocolError("service 8 has no operation " + op);
        }
    }

    @Override
    public Effects.Effect effect(final int opcode, final In payload) {
        throw new ProtocolError("service 8 has no effects");
    }
}
