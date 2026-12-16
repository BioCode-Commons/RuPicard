package org.rupicard.boot.svc;

import htsjdk.samtools.util.IOUtil;
import java.io.File;
import java.io.FileWriter;
import org.rupicard.boot.Effects;
import org.rupicard.boot.Family;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Tokens;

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

    // CHECK kinds
    static final int C_WRITABLE = 0;

    // PATH kinds
    static final int P_NAME = 0;
    static final int P_PARENT = 1;
    static final int P_CHILD = 2;

    @Override
    public int call(final int op, final long handle, final In in, final Out out) {
        switch (op) {
            case CHECK:
                return check(in, out);
            case PATH:
                return path(in, out);
            case WRITE_TEXT:
                return writeText(in, out);
            default:
                throw new ProtocolError("service 5 has no operation " + op);
        }
    }

    @Override
    public Effects.Effect effect(final int opcode, final In payload) {
        throw new ProtocolError("service 5 has no effects");
    }

    private static int check(final In in, final Out out) {
        final int kind = in.u8();
        final String path = in.strNonNull();
        in.end();
        if (kind != C_WRITABLE) {
            throw new ProtocolError("unknown file check " + kind);
        }
        try {
            IOUtil.assertFileIsWritable(new File(path));
            return Status.OK;
        } catch (final Throwable t) {
            return Tokens.raise(out, t);
        }
    }

    private static int path(final In in, final Out out) {
        final int kind = in.u8();
        switch (kind) {
            case P_NAME: {
                final String path = in.strNonNull();
                in.end();
                out.str(new File(path).getName());
                return Status.OK;
            }
            case P_PARENT: {
                final String path = in.strNonNull();
                in.end();
                final File parent = new File(path).getParentFile();
                out.str(parent == null ? null : parent.getPath());
                return Status.OK;
            }
            case P_CHILD: {
                final String parent = in.str();
                final String child = in.strNonNull();
                in.end();
                out.str(new File(parent == null ? null : new File(parent), child).getPath());
                return Status.OK;
            }
            default:
                throw new ProtocolError("unknown path operation " + kind);
        }
    }

    /**
     * {@code new FileWriter(file)}, {@code write(text)}, {@code close()}, as stock calls them: a
     * failed write leaves the writer open, so whatever it still holds is never written.
     */
    private static int writeText(final In in, final Out out) {
        final String path = in.strNonNull();
        final String text = in.strNonNull();
        in.end();
        try {
            final FileWriter writer = new FileWriter(new File(path));
            writer.write(text);
            writer.close();
            return Status.OK;
        } catch (final Throwable t) {
            return Tokens.raise(out, t);
        }
    }
}
