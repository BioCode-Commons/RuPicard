package org.rupicard.boot.svc;

import htsjdk.samtools.SAMUtils;
import java.io.File;
import org.rupicard.boot.Effects;
import org.rupicard.boot.Family;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;

/**
 * Service family 2, Reads. Until B2 takes it over it holds S0B's one operation
 * (docs/BOUNDARY.md).
 */
public final class Family2 implements Family {
    /** Loaded by {@link org.rupicard.boot.Boot} through its name. */
    public Family2() {}

    static final int READ_GROUP_CHECKSUM = 19;

    @Override
    public int call(final int op, final long handle, final In in, final Out out) throws Stock.Raised {
        if (op != READ_GROUP_CHECKSUM) {
            throw new ProtocolError("service 2 has no operation " + op);
        }
        if (handle != 0) {
            throw new ProtocolError("operation 2." + op + " takes no handle");
        }
        final String input = in.strNonNull();
        final String reference = in.str();
        in.end();
        out.str(Stock.call(() -> SAMUtils.calculateReadGroupRecordChecksum(new File(input),
                reference == null ? null : new File(reference))));
        return Status.OK;
    }

    @Override
    public Effects.Effect effect(final int opcode, final In payload) {
        throw new ProtocolError("service 2 has no effects");
    }
}
