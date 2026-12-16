package org.rupicard.boot;

import java.util.Arrays;

/**
 * Exception tokens. A Throwable raised by stock's code inside a {@link Stock#call} is kept here, and
 * Rust gets a token: its id, the context (the failing effect's index in a replay), and the cause
 * chain as class, message and toString() per level. Rust raises it where stock would throw: it
 * may catch it (and release it) or end the command by rethrowing the very same object from
 * {@code Boot.main}. Tokens are numbered 1, 2, ... and no number is given out twice (L171). The
 * outcome of a command has 56 bits for one ({@link Boot#finish}).
 */
public final class Tokens {
    private Tokens() {}

    /** Context of a token that is not tied to an effect. */
    public static final int NO_CONTEXT = -1;
    /** Longest cause chain shipped; a longer or cyclic chain is cut there. */
    public static final int MAX_CHAIN = 64;

    private static Throwable[] table = new Throwable[16];
    /** The token of each place in {@code table}; 0 where it is free. */
    private static long[] ids = new long[16];
    private static long next = 1;
    private static int live;
    private static int peak;

    public static synchronized long put(final Throwable t) {
        if (t == null) {
            throw new ProtocolError("a null Throwable cannot be a token");
        }
        if (next > Boot.OUTCOME_VALUE) {
            throw new ProtocolError("no token numbers are left");
        }
        int i = place(0);
        if (i < 0) {
            i = table.length;
            table = Arrays.copyOf(table, 2 * i);
            ids = Arrays.copyOf(ids, 2 * i);
        }
        table[i] = t;
        ids[i] = next++;
        live++;
        peak = Math.max(peak, live);
        return ids[i];
    }

    private static int place(final long id) {
        for (int i = 0; i < ids.length; i++) {
            if (ids[i] == id) {
                return i;
            }
        }
        return -1;
    }

    public static synchronized Throwable get(final long id) {
        final int i = id < 1 ? -1 : place(id);
        if (i < 0) {
            throw new ProtocolError("unknown token " + id);
        }
        return table[i];
    }

    public static synchronized void release(final long id) {
        get(id);
        take(id);
    }

    /** The Throwable of a token, removed from the table; null if there is none. */
    public static synchronized Throwable take(final long id) {
        final int i = id < 1 ? -1 : place(id);
        if (i < 0) {
            return null;
        }
        final Throwable t = table[i];
        table[i] = null;
        ids[i] = 0;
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
     * Writes an EXCEPTION payload for what stock's code raised: i32 context, i64 token, i32 chain
     * length, then per level str class, str message (nullable), str toString. Anything written
     * before is dropped. There is no such method for a plain Throwable: only {@link Stock} can say
     * that it came from stock's code.
     *
     * A class may compute its message, and that may raise (Picard's MultiException does for a child
     * without a message). Stock meets it only where it asks for the text, so the chain ends before
     * such a level; with the Throwable itself it has length 0. The token is good all the same.
     */
    public static void write(final Out out, final Stock.Raised raised, final int context) {
        out.reset();
        final Throwable t = raised.thrown();
        final long id = put(t);
        final Throwable[] chain = new Throwable[MAX_CHAIN];
        final String[] texts = new String[2 * MAX_CHAIN];
        final int n = levels(t, chain, texts);
        out.i32(context);
        out.i64(id);
        out.i32(n);
        for (int i = 0; i < n; i++) {
            out.str(chain[i].getClass().getName());
            out.str(texts[2 * i]);
            out.str(texts[2 * i + 1]);
        }
    }

    /** Fills in the levels of the chain with their messages and toString(), and returns their number. */
    private static int levels(final Throwable t, final Throwable[] chain, final String[] texts) {
        final int[] n = new int[1];
        try {
            Stock.run(() -> {
                for (Throwable c = t; c != null && n[0] < MAX_CHAIN; c = c.getCause()) {
                    final int at = n[0];
                    for (int i = 0; i < at; i++) {
                        if (chain[i] == c) {
                            return;
                        }
                    }
                    texts[2 * at] = c.getMessage();
                    texts[2 * at + 1] = c.toString();
                    chain[at] = c;
                    n[0]++;
                }
            });
        } catch (final Stock.Raised e) {
            return n[0]; // the levels before the one that raised
        }
        return n[0];
    }
}
