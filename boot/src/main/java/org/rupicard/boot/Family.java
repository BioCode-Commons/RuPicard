package org.rupicard.boot;

/**
 * A service family: the class {@code org.rupicard.boot.svc.Family<N>} for family N, with a public
 * no-argument constructor. {@link Boot} loads it by name when the first call or effect of family N
 * arrives, so a family's dependencies load only when it is used, and adding a family edits no
 * shared file.
 */
public interface Family {
    /**
     * Runs one operation. Calls into stock's code go through {@link Stock}, and what they raise is
     * let out: {@link Boot} answers it as a token. Throws {@link ProtocolError} for a malformed
     * request; every Throwable but {@link Stock.Raised} is answered with PROTOCOL.
     *
     * @return the status (OK, EXCEPTION or NEED_INPUT); {@link Out} parks it under a ticket when
     *     the response outgrows the caller's buffer
     */
    int call(int op, long handle, In in, Out out) throws Stock.Raised;

    /**
     * Decodes one effect of the log. Decoding must not run third-party code with side effects:
     * that happens in {@link Effects.Effect#apply}, in log order.
     */
    Effects.Effect effect(int opcode, In payload);
}
