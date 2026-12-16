package org.rupicard.boot;

import java.util.Arrays;

/**
 * Exception tokens. A Throwable raised by stock's code inside a {@link Stock#call} is kept here, and
 * Rust gets a token: its id, the context (the failing effect's index in a replay), and the cause
 * chain as class, message and toString() per level. Rust raises it where stock would throw: it
 * may catch it (and release it) or end the command by rethrowing the very same object from
 * {@code Boot.main}.
 */
public final class Tokens {
    private Tokens() {}

    /** Context of a token that is not tied to an effect. */
    public static final int NO_CONTEXT = -1;
    /** Longest cause chain shipped; a longer or cyclic chain is cut there. */
    public static final int MAX_CHAIN = 64;

    private static Throwable[] table = new Throwable[16];
    private static int live;
    private static int peak;

    public static synchronized int put(final Throwable t) {
        if (t == null) {
            throw new ProtocolError("a null Throwable cannot be a token");
        }
        for (int i = 1; i < table.length; i++) {
            if (table[i] == null) {
                return store(i, t);
            }
        }
        final int i = table.length;
        table = Arrays.copyOf(table, 2 * table.length);
        return store(i, t);
    }

    private static int store(final int i, final Throwable t) {
        table[i] = t;
        live++;
        peak = Math.max(peak, live);
        return i;
    }

    public static synchronized Throwable get(final long id) {
        if (id < 1 || id >= table.length || table[(int) id] == null) {
            throw new ProtocolError("unknown token " + id);
        }
        return table[(int) id];
    }

    public static synchronized void release(final long id) {
        get(id);
        table[(int) id] = null;
        live--;
    }

    /** The Throwable of a token, removed from the table; null if there is none. */
    public static synchronized Throwable take(final int id) {
        if (id < 1 || id >= table.length || table[id] == null) {
            return null;
        }
        final Throwable t = table[id];
        table[id] = null;
        live--;
        return t;
    }

    public static synchronized int live() {
        return live;
    }

    public static synchronized int peak() {
        return peak;
    }

    /**
     * Writes an EXCEPTION payload for what stock's code raised: i32 context, i32 token, i32 chain
     * length, then per level str class, str message (nullable), str toString. Anything written
     * before is dropped. There is no such method for a plain Throwable: only {@link Stock} can say
     * that it came from stock's code.
     */
    public static void write(final Out out, final Stock.Raised raised, final int context) {
        out.reset();
        final Throwable t = raised.thrown();
        final int id = put(t);
        out.i32(context);
        out.i32(id);
        final Throwable[] chain = new Throwable[MAX_CHAIN];
        int n = 0;
        for (Throwable c = t; c != null && n < MAX_CHAIN; c = c.getCause()) {
            boolean seen = false;
            for (int i = 0; i < n && !seen; i++) {
                seen = chain[i] == c;
            }
            if (seen) {
                break;
            }
            chain[n++] = c;
        }
        out.i32(n);
        for (int i = 0; i < n; i++) {
            out.str(chain[i].getClass().getName());
            out.str(chain[i].getMessage());
            out.str(chain[i].toString());
        }
    }
}
