package org.rupicard.boot.svc;

import htsjdk.samtools.util.IOUtil;
import java.io.File;
import java.io.FileInputStream;
import java.io.FileOutputStream;
import java.io.FileWriter;
import java.io.UncheckedIOException;
import java.io.Writer;
import java.nio.ByteBuffer;
import java.nio.charset.CharacterCodingException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.Arrays;
import org.rupicard.boot.Effects;
import org.rupicard.boot.Family;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;

/**
 * Service family 5, Reference and bytes. Until B5 takes it over it holds S0B's three operations
 * (docs/BOUNDARY.md). A path is the {@code getPath()} of stock's File.
 */
public final class Family5 implements Family {
    /** Loaded by {@link org.rupicard.boot.Boot} through its name. */
    public Family5() {}

    static final int CHECK = 0;
    static final int PATH = 1;
    static final int WRITE_TEXT = 2;
    static final int UTF8_LINES_ERROR = 3;

    // CHECK kinds
    static final int C_WRITABLE = 0;
    static final int C_READABLE = 1;
    static final int C_OPEN_READ = 2;
    static final int C_OPEN_WRITE = 3;
    // Only after the corresponding native open has failed.
    static final int C_INPUT_OPEN = 4;
    static final int C_OUTPUT_OPEN = 5;
    static final int C_NIO_OUTPUT_OPEN = 6;
    static final int C_DIRECTORY_WRITABLE = 28;
    static final int C_DIRECTORY_READABLE = 29;

    // PATH kinds
    static final int P_NAME = 0;
    static final int P_PARENT = 1;
    static final int P_CHILD = 2;

    // WRITE_TEXT ways
    static final int W_FILE_WRITER = 0;
    static final int W_BUFFERED = 1;
    static final int W_LINES = 2;

    @Override
    public int call(final int op, final long handle, final In in, final Out out) throws Stock.Raised {
        if (handle != 0) {
            throw new ProtocolError("operation 5." + op + " takes no handle");
        }
        switch (op) {
            case CHECK:
                return check(in);
            case PATH:
                return path(in, out);
            case WRITE_TEXT:
                return writeText(in);
            case UTF8_LINES_ERROR:
                // Failed strict decoding in a Files.lines stream. No file reopen.
                final byte[] data = in.rest();
                if (data.length == 0 || data.length > 4) {
                    throw new ProtocolError("expected one failing UTF-8 sequence");
                }
                Stock.run(() -> {
                    try {
                        StandardCharsets.UTF_8.newDecoder().decode(ByteBuffer.wrap(data));
                    } catch (CharacterCodingException e) {
                        throw new UncheckedIOException(e);
                    }
                });
                return Status.OK;
            default:
                throw new ProtocolError("service 5 has no operation " + op);
        }
    }

    @Override
    public Effects.Effect effect(final int opcode, final In payload) {
        throw new ProtocolError("service 5 has no effects");
    }

    private static int check(final In in) throws Stock.Raised {
        final int kind = in.u8();
        final String path = in.strNonNull();
        in.end();
        final File file = new File(path);
        switch (kind) {
            case C_WRITABLE: Stock.run(() -> IOUtil.assertFileIsWritable(file)); break;
            case C_READABLE: Stock.run(() -> IOUtil.assertFileIsReadable(file)); break;
            case C_NIO_OUTPUT_OPEN:
                Stock.run(() -> Files.newOutputStream(new File(path).toPath()).close());
                break;
            case C_DIRECTORY_WRITABLE: Stock.run(() -> IOUtil.assertDirectoryIsWritable(file)); break;
            case C_DIRECTORY_READABLE: Stock.run(() -> IOUtil.assertDirectoryIsReadable(file)); break;
            // Only after a failed native open. No data is transferred.
            case C_OPEN_READ: Stock.run(() -> IOUtil.openFileForReading(file).close()); break;
            case C_OPEN_WRITE: Stock.run(() -> IOUtil.openFileForWriting(file).close()); break;
            case C_INPUT_OPEN:
                Stock.run(() -> new FileInputStream(new File(path)).close());
                break;
            case C_OUTPUT_OPEN:
                Stock.run(() -> new FileOutputStream(new File(path)).close());
                break;
            default: throw new ProtocolError("unknown file check " + kind);
        }
        return Status.OK;
    }

    private static int path(final In in, final Out out) throws Stock.Raised {
        final int kind = in.u8();
        switch (kind) {
            case P_NAME: {
                final String path = in.strNonNull();
                in.end();
                out.str(Stock.call(() -> new File(path).getName()));
                return Status.OK;
            }
            case P_PARENT: {
                final String path = in.strNonNull();
                in.end();
                final File parent = Stock.call(() -> new File(path).getParentFile());
                out.str(parent == null ? null : parent.getPath());
                return Status.OK;
            }
            case P_CHILD: {
                final String parent = in.str();
                final String child = in.strNonNull();
                in.end();
                final File file = Stock.call(() -> new File(parent == null ? null : new File(parent), child));
                out.str(file.getPath());
                return Status.OK;
            }
            default:
                throw new ProtocolError("unknown path operation " + kind);
        }
    }

    /**
     * The three ways in which stock writes a few texts to a file, whole, because nothing is seen
     * between their steps:
     *
     * <ul>
     *   <li>0: {@code new FileWriter(file)}, {@code write} for each text, {@code close()}. A failed
     *       write leaves the writer open, so what it still holds is never written.
     *   <li>1: the same with {@code Files.newBufferedWriter(path)} in a try-with-resources.
     *   <li>2: {@code Files.write(path, lines)}; a text is a line without its end.
     * </ul>
     */
    private static int writeText(final In in) throws Stock.Raised {
        final int how = in.u8();
        final String path = in.strNonNull();
        final String[] texts = in.strings(false);
        in.end();
        switch (how) {
            case W_FILE_WRITER:
                Stock.run(() -> {
                    final FileWriter writer = new FileWriter(new File(path));
                    for (final String text : texts) {
                        writer.write(text);
                    }
                    writer.close();
                });
                return Status.OK;
            case W_BUFFERED:
                Stock.run(() -> {
                    try (Writer writer = Files.newBufferedWriter(new File(path).toPath())) {
                        for (final String text : texts) {
                            writer.write(text);
                        }
                    }
                });
                return Status.OK;
            case W_LINES:
                Stock.run(() -> Files.write(new File(path).toPath(), Arrays.asList(texts)));
                return Status.OK;
            default:
                throw new ProtocolError("unknown way to write a text " + how);
        }
    }
}
