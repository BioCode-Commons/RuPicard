package org.rupicard.boot;

import java.io.IOException;
import java.io.OutputStream;
import java.io.PrintStream;
import java.util.Arrays;
import java.util.Formatter;
import java.util.Locale;
import org.rupicard.boot.pull.Held;

/**
 * The thread-aware standard stream (PLAN-v2 2.2 item 5; docs/BOUNDARY.md, "Captured output").
 *
 * <p>{@link #install} puts one in front of {@code System.out} and one in front of
 * {@code System.err}. A thread without a buffer (every thread, unless the boundary gave it one)
 * reaches the original stream through the same method it called, so nothing changes for it. What a
 * thread with a buffer prints is recorded there instead, call by call, and reaches the original
 * stream when Rust replays it through family 0's PRINT and FLUSH effects. The characters are
 * encoded then, by the original stream, so the bytes are the ones stock writes.
 *
 * <p>A raw byte write is recorded as text when every byte is ASCII. Any other raw write, and
 * closing a captured stream, cannot be replayed: it marks the buffer, and shipping the buffer is
 * then a {@link ProtocolError}. Code that kept the original stream before {@link #install} (a
 * log4j console appender) writes past this class; only what it prints on a thread with a buffer
 * would change its position.
 */
public final class Capture extends PrintStream {
    /** Stream numbers, as family 0's PRINT names them. */
    public static final int OUT = 1;
    public static final int ERR = 2;

    /** Event kinds: {@code print(String)}, {@code println(String)}, {@code println()}, {@code flush()}. */
    static final int PRINT = 0;
    static final int PRINTLN = 1;
    static final int NEWLINE = 2;
    static final int FLUSH = 3;

    /**
     * Recorded calls, in order. A buffer belongs to one thread at a time: its pump while that runs,
     * main while the pump is parked.
     */
    public static final class Buffer {
        private byte[] kinds = new byte[0];
        private String[] texts = new String[0];
        private int n;
        private String fault;
        private long bytes;

        public int size() {
            return n;
        }

        /** What the events hold, about: a lenient reader prints the whole line of a read with each error. */
        public long bytes() {
            return bytes;
        }

        private void add(final int stream, final int kind, final String text) {
            if (n == kinds.length) {
                kinds = Arrays.copyOf(kinds, Math.max(8, 2 * n));
                texts = Arrays.copyOf(texts, kinds.length);
            }
            kinds[n] = (byte) (stream << 4 | kind);
            texts[n++] = text;
            bytes += 8L + (text == null ? 0L : 48L + Held.text(text));
        }

        private void fail(final String message) {
            if (fault == null) {
                fault = message;
            }
        }

        /** Moves the events of {@code b} to the end of this buffer. */
        public void append(final Buffer b) {
            for (int i = 0; i < b.n; i++) {
                add(b.kinds[i] >> 4, b.kinds[i] & 15, b.texts[i]);
            }
            if (b.fault != null) {
                fail(b.fault);
            }
            b.clear();
        }

        public void clear() {
            Arrays.fill(texts, 0, n, null);
            n = 0;
            bytes = 0;
            fault = null;
        }

        /** True when nothing was recorded. */
        public boolean isEmpty() {
            return n == 0 && fault == null;
        }

        /**
         * Writes and forgets the events: i32 n, then n x (u8 stream, u8 kind, str text for print
         * and println).
         */
        public void write(final Out out) {
            if (fault != null) {
                throw new ProtocolError(fault);
            }
            out.i32(n);
            for (int i = 0; i < n; i++) {
                final int kind = kinds[i] & 15;
                out.i8(kinds[i] >> 4);
                out.i8(kind);
                if (kind == PRINT || kind == PRINTLN) {
                    out.str(texts[i]);
                }
            }
            clear();
        }
    }

    private static final ThreadLocal<Buffer> BUFFER = new ThreadLocal<>();
    private static Capture out;
    private static Capture err;

    private final PrintStream original;
    private final int stream;

    /** A stream in front of {@code original}; {@link #install} makes the two the JVM uses. */
    public Capture(final PrintStream original, final int stream) {
        super(OutputStream.nullOutputStream());
        this.original = original;
        this.stream = stream;
    }

    /** Puts a thread-aware stream in front of {@code System.out} and {@code System.err}, once. */
    public static synchronized void install() {
        if (out == null) {
            out = new Capture(System.out, OUT);
            err = new Capture(System.err, ERR);
            System.setOut(out);
            System.setErr(err);
        } else if (System.out != out || System.err != err) {
            throw new ProtocolError("System.out or System.err was replaced after the capture was installed");
        }
    }

    /** The installed stream that stands for {@code s}: itself, the one in front of it, or null. */
    public static synchronized PrintStream standingFor(final PrintStream s) {
        for (final Capture c : new Capture[] {out, err}) {
            if (c != null && (s == c || s == c.original)) {
                return c;
            }
        }
        return null;
    }

    /**
     * Gives the calling thread a buffer (null: none, so it prints directly).
     *
     * @return the buffer it had
     */
    public static Buffer swap(final Buffer b) {
        final Buffer old = BUFFER.get();
        if (b == null) {
            BUFFER.remove();
        } else {
            BUFFER.set(b);
        }
        return old;
    }

    /** The calling thread's buffer, or null. */
    public static Buffer current() {
        return BUFFER.get();
    }

    /** Stock's code prints, so this is ours under stock's frames ({@link Stock#callback}). */
    private void event(final Buffer b, final int kind, final String text) {
        Stock.callback(() -> {
            b.add(stream, kind, text);
            return null;
        });
    }

    // Every public method of PrintStream follows, so that none runs against the empty stream below
    // this class. The monitor is this object's: code that locks System.err around several calls
    // keeps them together, as it does with the original.

    @Override
    public void print(final String s) {
        final Buffer b = BUFFER.get();
        if (b != null) {
            event(b, PRINT, String.valueOf(s));
            return;
        }
        synchronized (this) {
            original.print(s);
        }
    }

    @Override
    public void println(final String s) {
        final Buffer b = BUFFER.get();
        if (b != null) {
            event(b, PRINTLN, String.valueOf(s));
            return;
        }
        synchronized (this) {
            original.println(s);
        }
    }

    @Override
    public void println() {
        final Buffer b = BUFFER.get();
        if (b != null) {
            event(b, NEWLINE, null);
            return;
        }
        synchronized (this) {
            original.println();
        }
    }

    @Override
    public void flush() {
        final Buffer b = BUFFER.get();
        if (b != null) {
            event(b, FLUSH, null);
            return;
        }
        synchronized (this) {
            original.flush();
        }
    }

    @Override
    public void print(final boolean v) {
        final Buffer b = BUFFER.get();
        if (b != null) {
            event(b, PRINT, String.valueOf(v));
            return;
        }
        synchronized (this) {
            original.print(v);
        }
    }

    @Override
    public void print(final char v) {
        final Buffer b = BUFFER.get();
        if (b != null) {
            event(b, PRINT, String.valueOf(v));
            return;
        }
        synchronized (this) {
            original.print(v);
        }
    }

    @Override
    public void print(final int v) {
        final Buffer b = BUFFER.get();
        if (b != null) {
            event(b, PRINT, String.valueOf(v));
            return;
        }
        synchronized (this) {
            original.print(v);
        }
    }

    @Override
    public void print(final long v) {
        final Buffer b = BUFFER.get();
        if (b != null) {
            event(b, PRINT, String.valueOf(v));
            return;
        }
        synchronized (this) {
            original.print(v);
        }
    }

    @Override
    public void print(final float v) {
        final Buffer b = BUFFER.get();
        if (b != null) {
            event(b, PRINT, String.valueOf(v));
            return;
        }
        synchronized (this) {
            original.print(v);
        }
    }

    @Override
    public void print(final double v) {
        final Buffer b = BUFFER.get();
        if (b != null) {
            event(b, PRINT, String.valueOf(v));
            return;
        }
        synchronized (this) {
            original.print(v);
        }
    }

    @Override
    public void print(final char[] v) {
        final Buffer b = BUFFER.get();
        if (b != null) {
            if (v == null) {
                super.print(v); // raises the original's exception
            }
            event(b, PRINT, String.valueOf(v));
            return;
        }
        synchronized (this) {
            original.print(v);
        }
    }

    @Override
    public void print(final Object v) {
        final Buffer b = BUFFER.get();
        if (b != null) {
            event(b, PRINT, String.valueOf(v));
            return;
        }
        synchronized (this) {
            original.print(v);
        }
    }

    @Override
    public void println(final boolean v) {
        final Buffer b = BUFFER.get();
        if (b != null) {
            event(b, PRINTLN, String.valueOf(v));
            return;
        }
        synchronized (this) {
            original.println(v);
        }
    }

    @Override
    public void println(final char v) {
        final Buffer b = BUFFER.get();
        if (b != null) {
            event(b, PRINTLN, String.valueOf(v));
            return;
        }
        synchronized (this) {
            original.println(v);
        }
    }

    @Override
    public void println(final int v) {
        final Buffer b = BUFFER.get();
        if (b != null) {
            event(b, PRINTLN, String.valueOf(v));
            return;
        }
        synchronized (this) {
            original.println(v);
        }
    }

    @Override
    public void println(final long v) {
        final Buffer b = BUFFER.get();
        if (b != null) {
            event(b, PRINTLN, String.valueOf(v));
            return;
        }
        synchronized (this) {
            original.println(v);
        }
    }

    @Override
    public void println(final float v) {
        final Buffer b = BUFFER.get();
        if (b != null) {
            event(b, PRINTLN, String.valueOf(v));
            return;
        }
        synchronized (this) {
            original.println(v);
        }
    }

    @Override
    public void println(final double v) {
        final Buffer b = BUFFER.get();
        if (b != null) {
            event(b, PRINTLN, String.valueOf(v));
            return;
        }
        synchronized (this) {
            original.println(v);
        }
    }

    @Override
    public void println(final char[] v) {
        final Buffer b = BUFFER.get();
        if (b != null) {
            if (v == null) {
                super.println(v); // raises the original's exception
            }
            event(b, PRINTLN, String.valueOf(v));
            return;
        }
        synchronized (this) {
            original.println(v);
        }
    }

    @Override
    public void println(final Object v) {
        final Buffer b = BUFFER.get();
        if (b != null) {
            event(b, PRINTLN, String.valueOf(v));
            return;
        }
        synchronized (this) {
            original.println(v);
        }
    }

    @Override
    public PrintStream format(final String format, final Object... args) {
        return format(null, format, args, false);
    }

    @Override
    public PrintStream format(final Locale l, final String format, final Object... args) {
        return format(l, format, args, true);
    }

    @Override
    public PrintStream printf(final String format, final Object... args) {
        return format(null, format, args, false);
    }

    @Override
    public PrintStream printf(final Locale l, final String format, final Object... args) {
        return format(l, format, args, true);
    }

    /** On a thread with a buffer the pieces a Formatter appends are the events, so that what it
     *  wrote before an IllegalFormatException is kept, as in the original. */
    private PrintStream format(final Locale l, final String format, final Object[] args, final boolean given) {
        if (BUFFER.get() != null) {
            @SuppressWarnings("resource") // closing the Formatter would close this stream
            final Formatter f =
                    new Formatter((Appendable) this, given ? l : Locale.getDefault(Locale.Category.FORMAT));
            f.format(format, args);
            return this;
        }
        synchronized (this) {
            if (given) {
                original.format(l, format, args);
            } else {
                original.format(format, args);
            }
        }
        return this;
    }

    @Override
    public PrintStream append(final CharSequence s) {
        print(String.valueOf(s));
        return this;
    }

    @Override
    public PrintStream append(final CharSequence s, final int start, final int end) {
        print(String.valueOf((s == null ? "null" : s).subSequence(start, end)));
        return this;
    }

    @Override
    public PrintStream append(final char c) {
        print(c);
        return this;
    }

    private void raw(final Buffer b, final byte[] a, final int off, final int len) {
        Stock.callback(() -> {
            record(b, a, off, len);
            return null;
        });
    }

    private void record(final Buffer b, final byte[] a, final int off, final int len) {
        final char[] c = new char[len];
        for (int i = 0; i < len; i++) {
            if (a[off + i] < 0) {
                b.fail("raw bytes that are not ASCII were written to a captured stream");
                return;
            }
            c[i] = (char) a[off + i];
        }
        b.add(stream, PRINT, new String(c));
    }

    @Override
    public void write(final int v) {
        final Buffer b = BUFFER.get();
        if (b != null) {
            raw(b, new byte[] {(byte) v}, 0, 1);
            return;
        }
        synchronized (this) {
            original.write(v);
        }
    }

    @Override
    public void write(final byte[] a) throws IOException {
        final Buffer b = BUFFER.get();
        if (b != null && a != null) { // null: the original raises
            raw(b, a, 0, a.length);
            return;
        }
        synchronized (this) {
            original.write(a);
        }
    }

    @Override
    public void writeBytes(final byte[] a) {
        final Buffer b = BUFFER.get();
        if (b != null && a != null) { // null: the original raises
            raw(b, a, 0, a.length);
            return;
        }
        synchronized (this) {
            original.writeBytes(a);
        }
    }

    @Override
    public void write(final byte[] a, final int off, final int len) {
        final Buffer b = BUFFER.get();
        // for a range outside the array the original raises, and writes nothing
        if (b != null && a != null && (off | len) >= 0 && len <= a.length - off) {
            raw(b, a, off, len);
            return;
        }
        synchronized (this) {
            original.write(a, off, len);
        }
    }

    @Override
    public boolean checkError() {
        final Buffer b = BUFFER.get();
        if (b != null) {
            event(b, FLUSH, null);
            return false;
        }
        synchronized (this) {
            return original.checkError();
        }
    }

    @Override
    public void close() {
        final Buffer b = BUFFER.get();
        if (b != null) {
            b.fail("a captured stream was closed");
            return;
        }
        synchronized (this) {
            original.close();
        }
    }
}
