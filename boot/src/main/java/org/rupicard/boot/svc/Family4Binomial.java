package org.rupicard.boot.svc;

import org.apache.commons.math3.distribution.BinomialDistribution;
import org.apache.commons.math3.random.Well19937c;
import org.rupicard.boot.Handles;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;
import org.rupicard.boot.Pending;

/**
 * BINOMIAL: for a new object (handle 0) i64 seed, i32 trials and f64 p, then i32 count. Answers the
 * handle, i32 done, the samples and a bool: whether stock's code threw after them. Stepwise, because
 * a sample has drawn from the generator when it throws. The next request, with count 0, raises it;
 * the object takes nothing after that but its release.
 */
final class Family4Binomial {
    private final BinomialDistribution distribution;
    private Pending pending;
    private boolean raised;

    private Family4Binomial(final long seed, final int trials, final double p) throws Stock.Raised {
        distribution = Stock.call(() -> new BinomialDistribution(new Well19937c(seed), trials, p));
    }

    static int sample(final long handle, final In in, final Out out) throws Stock.Raised {
        final long seed = handle == 0 ? in.i64() : 0;
        final int trials = handle == 0 ? in.i32() : 0;
        final double p = handle == 0 ? Family4.f64(in) : 0;
        final int count = Family4.times(in);
        in.end();
        final Family4Binomial b =
                handle == 0 ? new Family4Binomial(seed, trials, p) : Handles.get(handle, Family4Binomial.class);
        if (b.raised || b.pending != null && count != 0) {
            throw new ProtocolError("samples from a distribution that has thrown");
        }
        if (b.pending != null) {
            b.raised = true;
            throw b.pending.fetch();
        }
        final int[] samples = new int[count];
        final int[] at = new int[1];
        try {
            Family4.each(at, () -> {
                for (; at[0] < count; at[0]++) {
                    samples[at[0]] = b.distribution.sample();
                }
            });
        } catch (final Stock.Raised e) {
            b.pending = Pending.announced(e);
        }
        out.i64(handle == 0 ? Handles.put(b) : handle);
        out.i32(at[0]);
        for (int i = 0; i < at[0]; i++) {
            out.i32(samples[i]);
        }
        out.bool(b.pending != null);
        return Status.OK;
    }
}
