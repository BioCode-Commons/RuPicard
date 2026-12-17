package org.rupicard.boot.svc;

import java.util.ArrayList;
import java.util.Collections;
import java.util.Random;
import org.rupicard.boot.Handles;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;

/**
 * RANDOM: i64 seed for handle zero, u8 method, i32 count, then one i32 bound per
 * bounded draw. The result starts with the handle. Shuffle is a single Java call
 * regardless of the batch size. Subsequent pages just read its remaining indices.
 */
final class Family4Random {
    private final Random random;
    private ArrayList<Integer> positions;
    private int cursor;

    private Family4Random(final long seed) {
        random = new Random(seed);
    }

    static int next(final long handle, final In in, final Out out) throws Stock.Raised {
        final long seed = handle == 0 ? in.i64() : 0;
        final int method = in.u8();
        final int n = Family4.times(in);
        final int total = method == 6 ? in.count(0) : 0;
        final int[] bounds = new int[method == 1 ? n : 0];
        for (int i = 0; i < bounds.length; i++) bounds[i] = in.i32();
        in.end();
        final Family4Random g = handle == 0
                ? Stock.call(() -> new Family4Random(seed)) : Handles.get(handle, Family4Random.class);
        if (method > 7 || (method == 7) != (g.positions != null)) {
            throw new ProtocolError("unexpected Random method " + method);
        }
        if (method == 6) {
            g.positions = Stock.call(() -> {
                final ArrayList<Integer> indices = new ArrayList<>();
                for (int i = 0; i < total; i++) indices.add(i);
                Collections.shuffle(indices, g.random);
                return indices;
            });
            g.cursor = 0;
        }
        if (g.positions != null && n > g.positions.size() - g.cursor) {
            throw new ProtocolError("short shuffle");
        }
        // Delay registering a new handle until a possibly invalid bound has succeeded.
        final long[] values = new long[n];
        final int[] at = {0};
        Family4.each(at, () -> {
            for (; at[0] < n; at[0]++) {
                final int i = at[0];
                values[i] = switch (method) {
                    case 0 -> g.random.nextInt();
                    case 1 -> g.random.nextInt(bounds[i]);
                    case 2 -> Double.doubleToRawLongBits(g.random.nextDouble());
                    case 3 -> Float.floatToRawIntBits(g.random.nextFloat());
                    case 4 -> g.random.nextLong();
                    case 5 -> g.random.nextBoolean() ? 1 : 0;
                    default -> g.positions.get(g.cursor++);
                };
            }
        });
        if (g.positions != null && g.cursor == g.positions.size()) g.positions = null;
        out.i64(handle == 0 ? Handles.put(g) : handle);
        for (final long value : values) out.i64(value);
        return Status.OK;
    }
}
