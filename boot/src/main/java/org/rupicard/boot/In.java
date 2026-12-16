package org.rupicard.boot;

import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;

/**
 * Strict little-endian reader of a request payload (docs/BOUNDARY.md, "Wire format"). Every read
 * is bounds-checked against the payload; anything malformed is a {@link ProtocolError}, never an
 * allocation sized by untrusted input.
 */
public final class In {
    private final ByteBuffer b;

    /** @param b a little-endian buffer whose position and limit delimit the payload */
    public In(final ByteBuffer b) {
        this.b = b;
    }

    public int remaining() {
        return b.remaining();
    }

    private void need(final long n) {
        if (n < 0 || n > b.remaining()) {
            throw new ProtocolError("request truncated: " + n + " more bytes needed, " + b.remaining() + " left");
        }
    }

    public byte i8() {
        need(1);
        return b.get();
    }

    public int u8() {
        return i8() & 0xFF;
    }

    public boolean bool() {
        final int v = u8();
        if (v > 1) {
            throw new ProtocolError("boolean byte " + v);
        }
        return v == 1;
    }

    public short i16() {
        need(2);
        return b.getShort();
    }

    public char u16() {
        need(2);
        return b.getChar();
    }

    public int i32() {
        need(4);
        return b.getInt();
    }

    public long i64() {
        need(8);
        return b.getLong();
    }

    /** A count: a non-negative i32 whose items (each at least {@code minItemBytes}) fit. */
    public int count(final int minItemBytes) {
        final int n = i32();
        if (n < 0) {
            throw new ProtocolError("negative count " + n);
        }
        need((long) n * Math.max(0, minItemBytes));
        return n;
    }

    /**
     * A Java string: i32 length (-1 for null), u8 coder (0 Latin-1, 1 UTF-16LE), then the
     * characters.
     */
    public String str() {
        final int len = i32();
        if (len == -1) {
            return null;
        }
        if (len < -1) {
            throw new ProtocolError("string length " + len);
        }
        final int coder = u8();
        if (coder == 0) {
            need(len);
            final byte[] a = new byte[len];
            b.get(a);
            return new String(a, StandardCharsets.ISO_8859_1);
        }
        if (coder == 1) {
            need(2L * len);
            final char[] c = new char[len];
            for (int i = 0; i < len; i++) {
                c[i] = b.getChar();
            }
            return new String(c);
        }
        throw new ProtocolError("string coder " + coder);
    }

    /** A string that may not be null. */
    public String strNonNull() {
        final String s = str();
        if (s == null) {
            throw new ProtocolError("null string where a value is required");
        }
        return s;
    }

    /** i32 count, then that many strings (each may be null only if {@code nulls}). */
    public String[] strings(final boolean nulls) {
        final int n = count(4);
        final String[] out = new String[n];
        for (int i = 0; i < n; i++) {
            out[i] = nulls ? str() : strNonNull();
        }
        return out;
    }

    /** The next {@code n} bytes as a little-endian buffer of their own. */
    public ByteBuffer slice(final int n) {
        need(n);
        final ByteBuffer s = b.slice().order(ByteOrder.LITTLE_ENDIAN);
        s.limit(n);
        b.position(b.position() + n);
        return s;
    }

    /** The rest of the payload as bytes. */
    public byte[] rest() {
        final byte[] a = new byte[b.remaining()];
        b.get(a);
        return a;
    }

    /** Fails unless every payload byte was read. */
    public void end() {
        if (b.hasRemaining()) {
            throw new ProtocolError(b.remaining() + " trailing request bytes");
        }
    }
}
