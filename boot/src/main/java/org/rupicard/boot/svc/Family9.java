package org.rupicard.boot.svc;

import htsjdk.samtools.util.IOUtil;
import htsjdk.samtools.util.ProcessExecutor;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.io.OutputStream;
import org.rupicard.boot.Effects;
import org.rupicard.boot.Family;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;
import picard.util.RExecutor;

/** File and process primitives for the Rust RExecutor. */
public final class Family9 implements Family {
    @Override
    public int call(final int op, final long handle, final In in, final Out out) throws Stock.Raised {
        if (handle != 0) {
            throw new ProtocolError("service 9 takes no handle");
        }
        switch (op) {
            case 0: {
                final String resource = in.strNonNull();
                in.end();
                final InputStream source = Stock.call(() ->
                        RExecutor.class.getClassLoader().getResourceAsStream(resource));
                if (source == null) {
                    out.str(null);
                } else {
                    final File script = Stock.call(() -> {
                        OutputStream dest = null;
                        try {
                            final File file = File.createTempFile("script", ".R");
                            dest = IOUtil.openFileForWriting(file);
                            IOUtil.copyStream(source, dest);
                            return file;
                        } finally {
                            try {
                                source.close();
                            } catch (IOException ignored) {
                                // RExecutor discards close failures on both streams.
                            }
                            if (dest != null) {
                                try {
                                    dest.close();
                                } catch (IOException ignored) {
                                    // As above.
                                }
                            }
                        }
                    });
                    out.str(script.getPath());
                }
                break;
            }
            case 1: {
                final String[] command = in.strings(false);
                in.end();
                if (command.length < 2 || !"Rscript".equals(command[0])) {
                    throw new ProtocolError("invalid Rscript command");
                }
                out.i32(Stock.call(() -> ProcessExecutor.execute(command)));
                break;
            }
            case 2: {
                final String path = in.strNonNull();
                in.end();
                Stock.run(() -> IOUtil.deleteFiles(new File(path)));
                break;
            }
            default:
                throw new ProtocolError("service 9 has no operation " + op);
        }
        return Status.OK;
    }

    @Override
    public Effects.Effect effect(final int opcode, final In payload) {
        throw new ProtocolError("service 9 has no effects");
    }
}
