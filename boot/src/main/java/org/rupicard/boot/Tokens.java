package org.rupicard.boot;

import java.util.Arrays;

/**
 * Exception tokens. A Throwable raised by stock's code inside a {@link Stock#call} is kept here, and
 * Rust gets a token: its id, the context (the failing effect's index in a replay), and the cause
 * chain as class, message and toString() per level. Rust raises it where stock would throw: it
 * may catch it (and release it) or end the command by rethrowing the very same object from
 * {@code Boot.main}. The numbers count 1, 2, ... and none is given out twice (L171).
 */
public final class Tokens {
    private Tokens() {}

    /** Context of a token that is not tied to an effect. */
    public static final int NO_CONTEXT = -1;
    /** Longest cause chain shipped; a longer one is cut there, and Rust is told. */
    public static final int MAX_CHAIN = 64;

    private static Throwable[] table = new Throwable[16];
    /** The count of the token at each place in {@code table}; 0 where it is free. */
    private static long[] ids = new long[16];
    private static long next = 1;
    private static int live;
    private static int peak;

    public static synchronized long put(final Throwable t) {
        if (t == null) {
            throw new ProtocolError("a null Throwable cannot be a token");
        }
        final long id = Kind.number(Kind.TOKEN, next);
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
        return id;
    }

    private static int place(final long count) {
        for (int i = 0; i < ids.length; i++) {
            if (ids[i] == count) {
                return i;
            }
        }
        return -1;
    }

    public static synchronized Throwable get(final long id) {
        final long count = Kind.count(Kind.TOKEN, id);
        final int i = count == 0 ? -1 : place(count);
        if (i < 0) {
            throw new ProtocolError("unknown token " + count);
        }
        return table[i];
    }

    public static synchronized void release(final long id) {
        get(id);
        take(id);
    }

    /** The Throwable of a token, removed from the table; null if there is none. */
    public static synchronized Throwable take(final long id) {
        final long count = Kind.count(Kind.TOKEN, id);
        final int i = count == 0 ? -1 : place(count);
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
     * Writes an EXCEPTION payload for what stock's code raised: {@link #describe} of a new token.
     * Anything written before is dropped. There is no such method for a plain Throwable: only
     * {@link Stock} can say that it came from stock's code.
     */
    public static void write(final Out out, final Stock.Raised raised, final int context) {
        out.reset();
        describe(out, put(raised.thrown()), context);
    }

    // how a shipped chain ends
    static final int COMPLETE = 0;
    static final int TOO_LONG = 1;
    static final int CYCLE = 2;
    static final int CAUSE_RAISES = 3;

    /**
     * Writes what Rust gets to know of a token: i32 context, i64 token, u8 how the chain ends, i32
     * chain length, then per level str class, the message and the toString(). Both are u8 1 if the
     * Throwable raises when it is asked for them, else u8 0 and the str (the message is nullable).
     *
     * <p>A class may compute its message, and that may raise (Picard's MultiException does for a
     * child without a message). Stock meets it only where it asks for the text, and so does Rust.
     */
    public static void describe(final Out out, final long id, final int context) {
        final Throwable[] chain = new Throwable[MAX_CHAIN];
        final Object[] texts = new Object[2 * MAX_CHAIN];
        int n = 0;
        int end = COMPLETE;
        Object next = get(id);
        while (next != null) {
            if (next == RAISES) {
                end = CAUSE_RAISES;
                break;
            }
            final Throwable t = (Throwable) next;
            if (among(chain, n, t)) {
                end = CYCLE;
                break;
            }
            if (n == MAX_CHAIN) {
                end = TOO_LONG;
                break;
            }
            chain[n] = t;
            texts[2 * n] = ask(t, Ask.MESSAGE);
            texts[2 * n + 1] = ask(t, Ask.TEXT);
            n++;
            next = ask(t, Ask.CAUSE);
        }
        out.i32(context);
        out.i64(id);
        out.i8(end);
        out.i32(n);
        for (int i = 0; i < n; i++) {
            out.str(chain[i].getClass().getName());
            text(out, texts[2 * i]);
            text(out, texts[2 * i + 1]);
        }
    }

    private static boolean among(final Throwable[] chain, final int n, final Throwable t) {
        for (int i = 0; i < n; i++) {
            if (chain[i] == t) {
                return true;
            }
        }
        return false;
    }

    private static void text(final Out out, final Object text) {
        out.bool(text == RAISES);
        if (text != RAISES) {
            out.str((String) text);
        }
    }

    /** The answer of a Throwable that raises. */
    private static final Object RAISES = new Object();

    private static Object ask(final Throwable t, final int what) {
        try {
            return Stock.call(new Ask(t, what));
        } catch (final Stock.Raised e) {
            return RAISES;
        }
    }

    /** One question to a Throwable: its class answers, so it is stock's code. */
    private static final class Ask implements Stock.Call<Object> {
        static final int MESSAGE = 0;
        static final int TEXT = 1;
        static final int CAUSE = 2;

        private final Throwable t;
        private final int what;

        Ask(final Throwable t, final int what) {
            this.t = t;
            this.what = what;
        }

        @Override
        public Object run() {
            switch (what) {
                case MESSAGE:
                    return t.getMessage();
                case TEXT:
                    return t.toString();
                default:
                    return t.getCause();
            }
        }
    }
}
