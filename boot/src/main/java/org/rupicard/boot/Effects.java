package org.rupicard.boot;

/**
 * Replay of the effect log (service 0, op REPLAY). Rust queues effects in stock order (prints,
 * logs, global settings, record and header edits, sink operations) and flushes them in one call.
 *
 * <p>Two phases. First every effect is decoded and every handle it names is resolved; a malformed
 * log is a PROTOCOL error and nothing is applied. Then the effects run in order. Replay stops at
 * the first effect whose stock code throws: the effects before it have taken place, it and those
 * after it have not, and the answer is an EXCEPTION token whose context is the failing effect's
 * index. An error of our own in an effect is a PROTOCOL error.
 */
public final class Effects {
    private Effects() {}

    /** One decoded effect, ready to run. Its calls into stock's code go through {@link Stock}. */
    public interface Effect {
        void apply() throws Stock.Raised;
    }

    /** REPLAY: i32 count, then count x (u8 service, u8 opcode, i32 length, payload). */
    public static int replay(final In in, final Out out) {
        final int n = in.count(6);
        final Effect[] effects = new Effect[n];
        for (int i = 0; i < n; i++) {
            final int service = in.u8();
            final int opcode = in.u8();
            final int len = in.i32();
            if (len < 0) {
                throw new ProtocolError("effect " + i + ": negative length " + len);
            }
            final In p = new In(in.slice(len));
            try {
                effects[i] = parse(service, opcode, p);
                p.end();
            } catch (final ProtocolError e) {
                throw new ProtocolError("effect " + i + " (" + service + "." + opcode + "): " + e.getMessage());
            }
        }
        in.end();
        for (int i = 0; i < n; i++) {
            try {
                effects[i].apply();
            } catch (final Stock.Raised e) {
                Tokens.write(out, e, i);
                return Status.EXCEPTION;
            } catch (final Throwable t) {
                final String m = t instanceof ProtocolError ? t.getMessage() : t.toString();
                throw new ProtocolError("effect " + i + " misused the boundary while applied: " + m);
            }
        }
        out.i32(n);
        return Status.OK;
    }

    private static Effect parse(final int service, final int opcode, final In p) {
        return Boot.family(service).effect(opcode, p);
    }
}
