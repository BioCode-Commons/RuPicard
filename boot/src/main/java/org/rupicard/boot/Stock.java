package org.rupicard.boot;

import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;

/**
 * The one way from a Throwable to a token (docs/BOUNDARY.md, "Exceptions and tokens"). What stock's
 * code (Picard, HTSJDK, Barclay, GKL, the JDK called in their place) throws reaches Rust as a
 * token; an error of the boot jar's own code never does, because stock would not have thrown it.
 * So every call into stock's code runs inside {@link #call} or {@link #run}, with nothing else
 * in the body: no {@link In}, {@link Out}, {@link Handles} or other work of ours. Its results
 * go into locals, and the answer is written after it.
 *
 * <p>Only a {@link Raised} can become a token, and only this class makes one. Any other Throwable
 * that leaves an operation, an effect or a session is a failure of the boundary: PROTOCOL, and the
 * command ends with exit 70.
 */
public final class Stock {
    private Stock() {}

    /** Calls into stock's code, with a result. */
    public interface Call<T> {
        T run() throws Throwable;
    }

    /** Calls into stock's code without a result. A Call itself: wrapping it would cost a start 1 ms. */
    public interface Action extends Call<Void> {
        void act() throws Throwable;

        @Override
        default Void run() throws Throwable {
            act();
            return null;
        }
    }

    /**
     * What stock's code threw. A family may keep it and throw it again later, as often as it likes.
     */
    public static final class Raised extends Exception {
        private static final long serialVersionUID = 1L;

        private final transient Throwable thrown;
        private final int context;

        private Raised(final Throwable thrown, final int context) {
            super(null, null, false, false);
            this.thrown = thrown;
            this.context = context;
        }

        /** The very Throwable that stock's code threw. */
        public Throwable thrown() {
            return thrown;
        }

        /** The token's context: the failing step, or {@link Tokens#NO_CONTEXT}. */
        public int context() {
            return context;
        }

        /** The same Throwable as the failure of step {@code step} of an operation on a list. */
        public Raised at(final int step) {
            return new Raised(thrown, step);
        }

        @Override
        public String toString() {
            return "raised by stock: " + thrown.getClass().getName();
        }
    }

    /** The first failure of our own code inside a stock call; see {@link #callback}. */
    private static volatile ProtocolError fault;

    /**
     * Runs stock's code. What it throws comes out as {@link Raised}; a {@link ProtocolError}, a
     * {@link Sessions.Closed} and the Raised of a nested call come out as they are.
     */
    public static <T> T call(final Call<T> c) throws Raised {
        final T result;
        try {
            result = c.run();
        } catch (final ProtocolError | Sessions.Closed | Raised e) {
            check();
            throw e;
        } catch (final Throwable t) {
            check();
            throw new Raised(t, Tokens.NO_CONTEXT);
        }
        check();
        return result;
    }

    /** As {@link #call}, without a result. */
    public static void run(final Action a) throws Raised {
        call(a);
    }

    /**
     * Calls a method of stock's code by reflection. What the method throws is raised as it is, not
     * wrapped; a failure of the reflection itself is ours.
     */
    public static Object invoke(final Method m, final Object target, final Object... args) throws Raised {
        return call(() -> {
            try {
                return m.invoke(target, args);
            } catch (final InvocationTargetException e) {
                throw e.getCause();
            } catch (final IllegalAccessException | IllegalArgumentException e) {
                throw new ProtocolError("cannot call " + m + ": " + e);
            }
        });
    }

    /**
     * Runs our own code that stock's code calls back (a filter, an iterator, a comparator, a codec),
     * inside a {@link #call}. Two kinds of Throwable can leave it:
     *
     * <ul>
     *   <li>What stock's code raised in a {@link #call} made here is stock's. It goes back to
     *       stock's code as it is and does there what it does in stock.
     *   <li>Everything else is a failure of ours, and the command ends with exit 70. On the thread
     *       that made the surrounding call it is remembered and thrown; that call reports it even
     *       if stock's code catches or wraps it. On any other thread the command ends here and now:
     *       stock's code may wait for ever for a thread that threw (the JDK's parallel sort does),
     *       and nothing that it makes from here on is good.
     * </ul>
     *
     * Once a failure is remembered, our code is not run again before it is reported: every further
     * callback throws the same.
     */
    public static <T> T callback(final Call<T> ours) {
        final ProtocolError before = fault;
        if (before != null) {
            throw before;
        }
        try {
            return ours.run();
        } catch (final Sessions.Closed e) {
            throw e;
        } catch (final Raised r) {
            throw Stock.<RuntimeException>sneak(r.thrown);
        } catch (final Throwable t) {
            final ProtocolError e = ProtocolError.of("our code called by stock's failed", t);
            if (!Boot.callsStock(Thread.currentThread())) {
                Boot.internalError(e.getMessage());
            }
            synchronized (Stock.class) {
                if (fault == null) {
                    fault = e;
                }
            }
            throw e;
        }
    }

    /** The Throwable of a token Rust sends back to be raised in stock's code; the token is gone. */
    public static Raised again(final long token) {
        final Throwable t = Tokens.take(token);
        if (t == null) {
            throw new ProtocolError("unknown " + Kind.text(token));
        }
        return new Raised(t, Tokens.NO_CONTEXT);
    }

    /** Throws the failure of a {@link #callback} that nothing has reported yet. */
    static void check() {
        Boot.stopIfFailed();
        if (fault == null) {
            return;
        }
        final ProtocolError e;
        synchronized (Stock.class) {
            e = fault;
            fault = null;
        }
        if (e != null) {
            throw e;
        }
    }

    /** For {@link Boot}: fails once in a callback, so that every class it takes is there. */
    static void rehearse() {
        try {
            callback(new Call<Object>() {
                @Override
                public Object run() throws Throwable {
                    throw new Throwable(null, null, false, false) {
                        private static final long serialVersionUID = 1L;

                        @Override
                        public String toString() {
                            throw Boot.REHEARSAL;
                        }
                    };
                }
            });
        } catch (final ProtocolError e) {
            fault = null;
        }
    }

    @SuppressWarnings("unchecked")
    private static <E extends Throwable> E sneak(final Throwable t) throws E {
        throw (E) t;
    }
}
