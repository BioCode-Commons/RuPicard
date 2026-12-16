package org.rupicard.boot;

import java.nio.ByteBuffer;
import java.util.Arrays;

/**
 * Little-endian writer of a response. It writes straight into the response buffer; when the
 * response outgrows it, it moves to the heap and {@link #finish} parks the whole response under a
 * ticket (RESPONSE_TOO_SMALL). The operation is never run again: FETCH delivers the parked bytes.
 *
 * <p>On the heap it writes one piece of at most {@link #PIECE} bytes after the other. So nothing is
 * copied when it grows, and no large array is made: the collector finds room for one only where
 * enough lies free in a row, and doesn't move those that are there (L266).
 */
public final class Out {
    /** Responses are capped below 2 GiB (the status word carries a 32-bit length). */
    public static final int MAX = Integer.MAX_VALUE - 16;

    /** The largest array made here. The first one grows up to it. */
    static final int PIECE = 1 << 16;
    private static final int SMALLEST = 64;
    private static final byte[][] NO_PIECES = new byte[0][];
    private static final int[] NOTHING = new int[0];

    private final ByteBuffer direct;
    private int pos;
    /** What is being written to: this piece, or the response buffer if it is null. */
    private byte[] piece;
    /** Where it starts in the response, and where it ends. */
    private int base;
    private int end;
    /** The pieces before it, and how much of each is written. */
    private byte[][] pieces;
    private int[] written;
    private int count;

    /** @param direct the little-endian response buffer; written from index 0 */
    public Out(final ByteBuffer direct) {
        this.direct = direct;
        restart(null);
    }

    /** A writer that never uses a caller's buffer (effects, sessions, tickets). */
    public static Out onHeap() {
        final Out o = new Out(null);
        o.restart(new byte[SMALLEST]);
        return o;
    }

    public int size() {
        return pos;
    }

    /** Drops everything written so far (an operation that failed after writing). */
    public void reset() {
        restart(direct != null ? null : count > 0 ? pieces[0] : piece);
    }

    /** Starts again, with this piece or in the response buffer. */
    private void restart(final byte[] first) {
        pieces = NO_PIECES;
        written = NOTHING;
        count = 0;
        pos = 0;
        use(first);
    }

    /** Writes to {@code a} from here on. */
    private void use(final byte[] a) {
        piece = a;
        base = pos;
        final int room = a != null ? a.length : direct != null ? direct.capacity() : 0;
        end = (int) Math.min(MAX, (long) pos + room);
    }

    /** Closes the piece being written to; {@code a} follows. */
    private void next(final byte[] a) {
        if (pos > base) {
            if (count == pieces.length) {
                pieces = Arrays.copyOf(pieces, Math.max(4, 2 * count));
                written = Arrays.copyOf(written, pieces.length);
            }
            pieces[count] = piece;
            written[count++] = pos - base;
        }
        use(a);
    }

    private void limit(final int more) {
        if (more < 0 || (long) pos + more > MAX) {
            throw new ProtocolError("response larger than " + MAX + " bytes");
        }
    }

    /** Makes room for at least the first of {@code more} bytes to come. */
    private void room(final int more) {
        limit(more);
        if (pos < end || more == 0) {
            return;
        }
        if (piece == null) {
            toHeap(more);
        } else if (piece.length < PIECE) {
            final int used = pos - base;
            piece = Arrays.copyOf(piece, (int) Math.min(PIECE, Math.max(2L * piece.length, (long) used + more)));
            end = base + piece.length;
        } else {
            next(new byte[PIECE]);
        }
    }

    /** Moves what is in the response buffer to the heap. */
    private void toHeap(final int more) {
        final int size = pos;
        restart(new byte[(int) Math.min(PIECE, Math.max(SMALLEST, (long) size + more))]);
        while (pos < size) {
            if (pos == end) {
                next(new byte[PIECE]);
            }
            final int k = Math.min(size, end) - pos;
            direct.get(pos, piece, pos - base, k);
            pos += k;
        }
        if (pos == end) {
            next(new byte[PIECE]);
        }
    }

    public void i8(final int v) {
        if (pos >= end) {
            room(1);
        }
        if (piece == null) {
            direct.put(pos++, (byte) v);
        } else {
            piece[pos++ - base] = (byte) v;
        }
    }

    public void bool(final boolean v) {
        i8(v ? 1 : 0);
    }

    public void i16(final int v) {
        i8(v);
        i8(v >>> 8);
    }

    public void i32(final int v) {
        if (piece != null && end - pos >= 4) {
            final int at = pos - base;
            piece[at] = (byte) v;
            piece[at + 1] = (byte) (v >>> 8);
            piece[at + 2] = (byte) (v >>> 16);
            piece[at + 3] = (byte) (v >>> 24);
            pos += 4;
            return;
        }
        for (int k = 0; k < 4; k++) {
            i8(v >>> (8 * k));
        }
    }

    public void i64(final long v) {
        i32((int) v);
        i32((int) (v >>> 32));
    }

    public void bytes(final byte[] a, final int off, final int len) {
        limit(len);
        if (piece == null && len <= end - pos) {
            direct.put(pos, a, off, len);
            pos += len;
            return;
        }
        if (piece == null && len > 0) {
            toHeap(len);
        }
        for (int i = 0; i < len;) {
            room(len - i);
            final int k = Math.min(len - i, end - pos);
            System.arraycopy(a, off + i, piece, pos - base, k);
            pos += k;
            i += k;
        }
    }

    /** Appends what this heap writer holds to {@code out}. */
    public void copyTo(final Out out) {
        for (int i = 0; i < count; i++) {
            out.bytes(pieces[i], 0, written[i]);
        }
        out.bytes(piece, 0, pos - base);
    }

    /**
     * Appends what the heap writer {@code other} holds and empties it. Nothing is copied if it doesn't
     * fit into the response buffer: this response takes over the pieces.
     */
    public void take(final Out other) {
        limit(other.pos);
        if (piece == null && other.pos <= end - pos) {
            other.copyTo(this);
            other.reset();
            return;
        }
        if (piece == null) {
            toHeap(0);
        }
        for (int i = 0; i < other.count; i++) {
            append(other.pieces[i], other.written[i]);
        }
        append(other.piece, other.pos - other.base);
        other.restart(new byte[SMALLEST]);
    }

    private void append(final byte[] a, final int size) {
        next(a);
        pos += size;
    }

    /** Drops what was written after the first {@code size} bytes. */
    public void truncate(final int size) {
        if (size < 0 || size > pos) {
            throw new ProtocolError("cannot truncate " + pos + " bytes to " + size);
        }
        while (size < base) {
            pos = base - written[--count];
            use(pieces[count]);
            pieces[count] = null;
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
        for (int i = 0; i < n; i++) {
            final char c = s.charAt(i);
            i8(c);
            if (!latin1) {
                i8(c >>> 8);
            }
        }
    }

    /** The bytes written (heap responses only, or a copy of the direct ones). */
    public byte[] toByteArray() {
        final byte[] a = new byte[pos];
        if (piece == null) {
            direct.get(0, a, 0, pos);
            return a;
        }
        int at = 0;
        for (int i = 0; i < count; i++) {
            System.arraycopy(pieces[i], 0, a, at, written[i]);
            at += written[i];
        }
        System.arraycopy(piece, 0, a, at, pos - base);
        return a;
    }

    /** The status word for this response: in place, or parked under a ticket. */
    public long finish(final int status) {
        if (piece == null) {
            return Status.pack(status, pos);
        }
        final int size = pos;
        final Out response = onHeap();
        response.take(this);
        return Status.tooSmall(Tickets.park(status, response), size);
    }
}
