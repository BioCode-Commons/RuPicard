package org.rupicard.boot;

/**
 * What stock's code raised and a later request raises to Rust. Two kinds, told apart because the
 * command may end before that request comes:
 *
 * <ul>
 *   <li>{@link #announced}: an answer has told Rust that the exception follows (an operation on a
 *       list that stopped at a step). Rust has to fetch it. If the command ends with an exit code
 *       and one is left, the port went on where stock had thrown: exit 70. If the command ends
 *       with another Throwable, it is dropped without a word.
 *   <li>{@link #readAhead}: it belongs to an element that Rust has not asked for yet. Stock would
 *       not have met it either if the command ends before, so it is never reported.
 * </ul>
 */
public final class Pending {
    private static int unfetched;
    private static String first;

    private final Stock.Raised raised;
    private final boolean announced;
    private boolean fetched;

    private Pending(final Stock.Raised raised, final boolean announced) {
        this.raised = raised;
        this.announced = announced;
    }

    /** Rust is told that this exception follows, and has to fetch it. */
    public static synchronized Pending announced(final Stock.Raised raised) {
        if (unfetched++ == 0) {
            first = raised.thrown().getClass().getName();
        }
        return new Pending(raised, true);
    }

    /** The exception of an element read ahead: Rust may never get there. */
    public static Pending readAhead(final Stock.Raised raised) {
        return new Pending(raised, false);
    }

    /** The exception, to be thrown by the request that reaches it. */
    public Stock.Raised fetch() {
        synchronized (Pending.class) {
            if (announced && !fetched) {
                unfetched--;
            }
            fetched = true;
        }
        return raised;
    }

    /** For a command that ends with an exit code: no announced exception may be left. */
    static synchronized void check() {
        if (unfetched > 0) {
            throw new ProtocolError(
                    "the command ended, but " + unfetched + " announced exception(s) were never fetched; one was " + first);
        }
    }
}
