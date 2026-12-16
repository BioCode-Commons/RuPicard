package org.rupicard.boot.svc;

import htsjdk.samtools.SAMUtils;
import java.io.File;
import org.rupicard.boot.Effects;
import org.rupicard.boot.Family;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Tokens;

/**
 * Service family 2, Reads. Until B2 takes it over it holds S0B's one operation
 * (docs/BOUNDARY.md).
 */
public final class Family2 implements Family {
    /** Loaded by {@link org.rupicard.boot.Boot} through its name. */
    public Family2() {}

    static final int READ_GROUP_CHECKSUM = 0;

    @Override
    public int call(final int op, final long handle, final In in, final Out out) {
        if (op != READ_GROUP_CHECKSUM) {
            throw new ProtocolError("service 2 has no operation " + op);
        }
        final String input = in.strNonNull();
        final String reference = in.str();
        in.end();
        try {
            out.str(SAMUtils.calculateReadGroupRecordChecksum(new File(input),
                    reference == null ? null : new File(reference)));
            return Status.OK;
        } catch (final Throwable t) {
            return Tokens.raise(out, t);
        }
    }

    @Override
    public Effects.Effect effect(final int opcode, final In payload) {
        throw new ProtocolError("service 2 has no effects");
    }
}
