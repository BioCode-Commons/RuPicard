package org.rupicard.boot.svc;

import htsjdk.samtools.util.BlockCompressedOutputStream;
import htsjdk.samtools.util.BlockCompressedStreamConstants;
import java.io.ByteArrayOutputStream;
import java.nio.file.Path;
import org.rupicard.boot.Effects;
import org.rupicard.boot.Family;
import org.rupicard.boot.Handles;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;

/** One in-memory HTSJDK compressor per BGZF stream. It never opens a file. */
public final class Family8 implements Family {
    private record Stream(ByteArrayOutputStream buffer, BlockCompressedOutputStream writer) {}

    @Override
    public int call(final int op, final long handle, final In in, final Out out) throws Stock.Raised {
        switch (op) {
            case 0: {
                final int level = in.i32();
                in.end();
                if (handle != 0 || level < 0 || level > 9 || level == 1 || level == 2) {
                    throw new ProtocolError("invalid BGZF open");
                }
                final ByteArrayOutputStream buffer = new ByteArrayOutputStream();
                final BlockCompressedOutputStream writer = Stock.call(() -> new BlockCompressedOutputStream(
                        buffer, (Path) null, level, BlockCompressedOutputStream.getDefaultDeflaterFactory()));
                out.i64(Handles.put(new Stream(buffer, writer)));
                return Status.OK;
            }
            case 1: {
                final Stream stream = Handles.get(handle, Stream.class);
                if (in.remaining() == 0 || in.remaining() > 8 * BlockCompressedStreamConstants.DEFAULT_UNCOMPRESSED_BLOCK_SIZE) {
                    throw new ProtocolError("invalid BGZF batch");
                }
                final byte[] raw = in.rest();
                stream.buffer.reset();
                Stock.run(() -> {
                    stream.writer.write(raw);
                    stream.writer.flush();
                });
                out.bytes(stream.buffer.toByteArray());
                return Status.OK;
            }
            case 2: {
                in.end();
                final Stream stream = Handles.get(handle, Stream.class);
                // Each request ended on a block boundary. Rust owns the terminator.
                Stock.run(() -> stream.writer.close(false));
                return Status.OK;
            }
            default:
                throw new ProtocolError("service 8 has no operation " + op);
        }
    }

    @Override
    public Effects.Effect effect(final int opcode, final In payload) {
        throw new ProtocolError("service 8 has no effects");
    }
}
