package org.rupicard.boot.svc;

import java.util.Random;
import org.rupicard.boot.Handles;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;

/**
 * GAUSSIAN: for a new generator (handle 0) i64 seed, then i32 count. Answers the handle and count x
 * f64: {@code Random.nextGaussian()}. Nothing else may draw from the same generator.
 */
final class Family4Gaussian {
    private final Random random;

    private Family4Gaussian(final long seed) throws Stock.Raised {
        random = Stock.call(() -> new Random(seed));
    }

    static int next(final long handle, final In in, final Out out) throws Stock.Raised {
        final long seed = handle == 0 ? in.i64() : 0;
        final double[] draws = new double[Family4.times(in)];
        in.end();
        final Family4Gaussian g = handle == 0 ? new Family4Gaussian(seed) : Handles.get(handle, Family4Gaussian.class);
        Stock.run(() -> {
            for (int i = 0; i < draws.length; i++) {
                draws[i] = g.random.nextGaussian();
            }
        });
        out.i64(handle == 0 ? Handles.put(g) : handle);
        for (final double d : draws) {
            Family4.f64(out, d);
        }
        return Status.OK;
    }
}
