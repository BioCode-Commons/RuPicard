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
        return t instanceof ProtocolError ? (ProtocolError) t : new ProtocolError(what + ": " + t);
    }
}
