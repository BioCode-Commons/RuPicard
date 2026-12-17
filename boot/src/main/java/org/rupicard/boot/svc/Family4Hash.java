package org.rupicard.boot.svc;

import java.util.Objects;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;
import org.rupicard.boot.Values;

/** HASH: n x value[], answered by n x i32: {@code Objects.hash(values...)}. */
final class Family4Hash {
    private Family4Hash() {}

    static int hash(final In in, final Out out) throws Stock.Raised {
        final Object[][] lists = new Object[Family4.items(in, 4)][];
        for (int i = 0; i < lists.length; i++) {
            lists[i] = Values.readArray(in);
            for (final Object o : lists[i]) {
                hashable(o);
            }
        }
        in.end();
        final int[] hashes = new int[lists.length];
        final int[] at = new int[1];
        Family4.each(at, () -> {
            for (; at[0] < lists.length; at[0]++) {
                hashes[at[0]] = Objects.hash(lists[at[0]]);
            }
        });
        for (final int h : hashes) {
            out.i32(h);
        }
        return Status.OK;
    }

    /** The value, if its class specifies hashCode and equals by the value alone. */
    static Object hashable(final Object o) {
        if (o == null || o instanceof String || o instanceof Boolean || o instanceof Character
                || o instanceof Byte || o instanceof Short || o instanceof Integer || o instanceof Long
                || o instanceof Float || o instanceof Double) {
            return o;
        }
        throw new ProtocolError("no hash code by value: " + o.getClass().getName());
    }
}
