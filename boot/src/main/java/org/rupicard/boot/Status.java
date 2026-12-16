package org.rupicard.boot;

import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;

/**
 * The status word {@link Boot#call} returns (docs/BOUNDARY.md, "Statuses").
 *
 * <pre>
 * bits 63..56  status
 * OK, EXCEPTION, NEED_INPUT, PROTOCOL:  bits 31..0 = length of the response payload
 * RESPONSE_TOO_SMALL:                   bits 55..32 = ticket, bits 31..0 = bytes needed
 * </pre>
 */
public final class Status {
    private Status() {}

    public static final int OK = 0;
    public static final int EXCEPTION = 1;
    public static final int TOO_SMALL = 2;
    public static final int NEED_INPUT = 3;
    /** Not one of the four statuses: the call was malformed (a boundary bug). */
    public static final int PROTOCOL = 0x7F;

    public static long pack(final int status, final int length) {
        return ((long) status << 56) | (length & 0xFFFFFFFFL);
    }

    public static long tooSmall(final int ticket, final int needed) {
        return ((long) TOO_SMALL << 56) | ((long) ticket << 32) | (needed & 0xFFFFFFFFL);
    }

    /**
     * A PROTOCOL answer: the message as UTF-8 bytes, cut to what fits in the response buffer.
     */
    public static long protocol(final ByteBuffer resp, final String message) {
        if (resp == null) {
            return pack(PROTOCOL, 0);
        }
        final byte[] m = String.valueOf(message).getBytes(StandardCharsets.UTF_8);
        final ByteBuffer b = resp.duplicate().order(ByteOrder.LITTLE_ENDIAN);
        final int n = Math.min(m.length, b.capacity());
        for (int i = 0; i < n; i++) {
            b.put(i, m[i]);
        }
        return pack(PROTOCOL, n);
    }
}
