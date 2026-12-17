package org.rupicard.boot.svc;

import org.rupicard.boot.ProtocolError;

final class Family4Hash {
    private Family4Hash() {}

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
