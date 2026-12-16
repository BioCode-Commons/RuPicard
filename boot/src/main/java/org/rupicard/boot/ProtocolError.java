package org.rupicard.boot;

/**
 * A malformed request or a misuse of the protocol: a bug of the boundary, never a stock
 * behaviour. {@link Boot#call} answers it with PROTOCOL; the core treats that as an internal
 * error (exit 70).
 */
public final class ProtocolError extends RuntimeException {
    private static final long serialVersionUID = 1L;

    public ProtocolError(final String message) {
        super(message, null, false, false);
    }

    /**
     * What to throw when the boundary's own work on an element failed, for example for lack of memory.
     * Passed on as it is, {@code t} would look like an error of HTSJDK at that place: a tool could
     * catch it and go on without the element.
     */
    public static ProtocolError of(final String what, final Throwable t) {
        if (t instanceof ProtocolError) {
            return (ProtocolError) t;
        }
        try {
            final String text = t.toString();
            return new ProtocolError(what + ": " + text);
        } catch (final Throwable again) {
            // no memory for a message either: still never an error of HTSJDK
            return WITHOUT_MESSAGE;
        }
    }

    private static final ProtocolError WITHOUT_MESSAGE =
            new ProtocolError("the boundary's own work failed, and the message for it too");
}
