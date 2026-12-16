package org.rupicard.boot;

/**
 * A service family: the class {@code org.rupicard.boot.svc.Family<N>} for family N, with a public
 * no-argument constructor. {@link Boot} loads it by name when the first call or effect of family N
 * arrives, so a family's dependencies load only when it is used, and adding a family edits no
 * shared file.
 */
public interface Family {
    /**
     * Runs one operation. Throws {@link ProtocolError} for a malformed request; any other
     * Throwable of a third-party call must be answered as a token ({@link Tokens#raise}).
     *
     * @return the status (OK, EXCEPTION or NEED_INPUT); {@link Out} parks it under a ticket when
     *     the response outgrows the caller's buffer
     */
    int call(int op, long handle, In in, Out out);

    /**
     * Decodes one effect of the log. Decoding must not run third-party code with side effects:
     * that happens in {@link Effects.Effect#apply}, in log order.
     */
    Effects.Effect effect(int opcode, In payload);
}
