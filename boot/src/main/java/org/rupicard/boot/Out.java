package org.rupicard.boot;

import java.nio.ByteBuffer;
import java.util.Arrays;

/**
 * Little-endian writer of a response. It writes straight into the response buffer; when the
 * response outgrows it, it moves to the heap and {@link #finish} parks the whole response under a
 * ticket (RESPONSE_TOO_SMALL). The operation is never run again: FETCH delivers the parked bytes.
 */
public final class Out {
    /** Responses are capped below 2 GiB (the status word carries a 32-bit length). */
    public static final int MAX = Integer.MAX_VALUE - 16;

    /** From this size on the heap array grows by a quarter, no longer to twice its size (L215). */
    private static final int DOUBLES_TO = 1 << 20;

    private final ByteBuffer direct;
    private byte[] heap;
    private int pos;

    /** @param direct the little-endian response buffer; written from index 0 */
    public Out(final ByteBuffer direct) {
        this.direct = direct;
    }

    /** A writer that never uses a caller's buffer (effects, sessions, tickets). */
    public static Out onHeap() {
        final Out o = new Out(null);
        o.heap = new byte[64];
        return o;
    }

    public int size() {
        return pos;
    }

    /** Drops everything written so far (an operation that failed after writing). */
    public void reset() {
        pos = 0;
        if (direct != null) {
            heap = null;
        }
    }

    private void ensure(final int n) {
        if (n < 0 || (long) pos + n > MAX) {
            throw new ProtocolError("response larger than " + MAX + " bytes");
        }
        if (heap == null) {
            if (pos + n <= direct.capacity()) {
                return;
            }
            move(Math.max(64L, Math.max((long) pos + n, grown(direct.capacity()))));
        } else if (pos + n > heap.length) {
            move(Math.max((long) pos + n, grown(heap.length)));
        }
    }

    private static long grown(final int size) {
        return size + (size < DOUBLES_TO ? (long) size : size / 4);
    }

    /** Moves what was written into a heap array of this size. */
    private void move(final long size) {
        final byte[] a = new byte[(int) Math.min(MAX, size)];
        if (heap == null) {
            for (int i = 0; i < pos; i++) {
                a[i] = direct.get(i);
            }
        } else {
            System.arraycopy(heap, 0, a, 0, pos);
        }
        heap = a;
    }

    /**
     * Makes room for exactly {@code n} more bytes. A response whose size is known then needs one array
     * on the heap, which {@link #finish} parks as it is.
     */
    public void reserve(final long n) {
        if (n < 0 || pos + n > MAX) {
            throw new ProtocolError("response larger than " + MAX + " bytes");
        }
        if (pos + n > (heap == null ? direct.capacity() : heap.length)) {
            move(pos + n);
        }
    }

    private void put(final int at, final byte v) {
        if (heap == null) {
            direct.put(at, v);
        } else {
            heap[at] = v;
        }
    }

    public void i8(final int v) {
        ensure(1);
        put(pos++, (byte) v);
    }

    public void bool(final boolean v) {
        i8(v ? 1 : 0);
    }

    public void i16(final int v) {
        ensure(2);
        put(pos++, (byte) v);
        put(pos++, (byte) (v >>> 8));
    }

    public void i32(final int v) {
        ensure(4);
        for (int k = 0; k < 4; k++) {
            put(pos++, (byte) (v >>> (8 * k)));
        }
    }

    public void i64(final long v) {
        ensure(8);
        for (int k = 0; k < 8; k++) {
            put(pos++, (byte) (v >>> (8 * k)));
        }
    }

    public void bytes(final byte[] a, final int off, final int len) {
        ensure(len);
        if (heap == null) {
            direct.put(pos, a, off, len);
        } else {
            System.arraycopy(a, off, heap, pos, len);
        }
        pos += len;
    }

    /** Appends what this heap writer holds to {@code out}. */
    public void copyTo(final Out out) {
        out.bytes(heap, 0, pos);
    }

    /** Drops what was written after the first {@code size} bytes. */
    public void truncate(final int size) {
        if (size < 0 || size > pos) {
            throw new ProtocolError("cannot truncate " + pos + " bytes to " + size);
        }
        pos = size;
    }

    public void bytes(final byte[] a) {
        bytes(a, 0, a.length);
    }

    /** A Java string, Latin-1 when every char fits, else UTF-16LE (lossless either way). */
    public void str(final String s) {
        if (s == null) {
            i32(-1);
            return;
        }
        final int n = s.length();
        boolean latin1 = true;
        for (int i = 0; i < n && latin1; i++) {
            latin1 = s.charAt(i) <= 0xFF;
        }
        i32(n);
        i8(latin1 ? 0 : 1);
        if (latin1) {
            ensure(n);
            for (int i = 0; i < n; i++) {
                put(pos++, (byte) s.charAt(i));
            }
        } else {
            ensure(2 * n);
            for (int i = 0; i < n; i++) {
                final char c = s.charAt(i);
                put(pos++, (byte) c);
                put(pos++, (byte) (c >>> 8));
            }
        }
    }

    /** The bytes written (heap responses only, or a copy of the direct ones). */
    public byte[] toByteArray() {
        if (heap != null) {
            return Arrays.copyOf(heap, pos);
        }
        final byte[] a = new byte[pos];
        for (int i = 0; i < pos; i++) {
            a[i] = direct.get(i);
        }
        return a;
    }

    /** The status word for this response: in place, or parked under a ticket. */
    public long finish(final int status) {
        if (heap == null) {
            return Status.pack(status, pos);
        }
        final byte[] response = heap.length == pos ? heap : Arrays.copyOf(heap, pos);
        heap = null;
        return Status.tooSmall(Tickets.park(status, response), pos);
    }
}
