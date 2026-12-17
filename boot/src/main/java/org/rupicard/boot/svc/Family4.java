package org.rupicard.boot.svc;

import org.rupicard.boot.Caps;
import org.rupicard.boot.Effects;
import org.rupicard.boot.Family;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Stock;

/** Order operations from port/ubase-f4-use (0d606d5). */
public final class Family4 implements Family {
    /** Loaded by {@link org.rupicard.boot.Boot} through its name. */
    public Family4() {}

    static final int ORDER = 5;
    static final int ORDERS = 11;

    @Override
    public int call(final int op, final long handle, final In in, final Out out) throws Stock.Raised {
        switch (op) {
            case ORDER:
                return Family4Order.call(handle, in, out);
            case ORDERS:
                return Family4Orders.call(in, out);
            default:
                throw new ProtocolError("service 4 has no operation " + op);
        }
    }

    @Override
    public Effects.Effect effect(final int opcode, final In payload) {
        throw new ProtocolError("service 4 has no effects");
    }

    /** The number of items, each of at least {@code minItemBytes}. */
    static int items(final In in, final int minItemBytes) {
        final int n = in.count(minItemBytes);
        if (n > Caps.MAX_RECORDS) {
            throw new ProtocolError(n + " items in one request");
        }
        return n;
    }
}
