package org.rupicard.boot.svc;

import org.apache.commons.math3.random.MersenneTwister;
import org.apache.commons.math3.random.RandomDataGenerator;
import org.rupicard.boot.Caps;
import org.rupicard.boot.Handles;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;

/**
 * PERMUTATION: for a new generator (handle 0) i64 seed; then i32 n, i32 k and i32 times. Answers the
 * handle and times x k x i32. {@code nextPermutation} checks n and k before it draws, and they are
 * the same for all of a request, so what it throws comes before the request has changed anything.
 */
final class Family4Permutation {
    private Family4Permutation() {}

    static int next(final long handle, final In in, final Out out) throws Stock.Raised {
        final long seed = handle == 0 ? in.i64() : 0;
        final int n = in.i32();
        final int k = in.i32();
        final int times = Family4.times(in);
        in.end();
        if (times > 1 && (long) Math.max(0, k) * times * 4 > Caps.MAX_BYTES) {
            throw new ProtocolError(times + " permutations of " + k + " in one request");
        }
        final RandomDataGenerator g = handle == 0
                ? Stock.call(() -> new RandomDataGenerator(new MersenneTwister(seed)))
                : Handles.get(handle, RandomDataGenerator.class);
        final int[][] r = new int[times][];
        for (int i = 0; i < times; i++) {
            try {
                r[i] = Stock.call(() -> g.nextPermutation(n, k));
            } catch (final Stock.Raised e) {
                if (i > 0) {
                    throw ProtocolError.of("permutation " + i + " throws after the first", e.thrown());
                }
                throw e;
            }
        }
        out.i64(handle == 0 ? Handles.put(g) : handle);
        for (final int[] p : r) {
            for (final int v : p) {
                out.i32(v);
            }
        }
        return Status.OK;
    }
}
