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
}
