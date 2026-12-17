package org.rupicard.boot.svc;

import htsjdk.samtools.util.FormatUtil;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;

/** HTSJDK FormatUtil, paired integer and double columns, in both directions. */
final class Family4Numbers {
    private Family4Numbers() {}

    static int call(final In in, final Out out) throws Stock.Raised {
        final boolean parse = in.bool();
        final int n = Family4.items(in, parse ? 8 : 12);
        final int[] ints = new int[n];
        final double[] doubles = new double[n];
        final String[] left = new String[n];
        final String[] right = new String[n];
        for (int i = 0; i < n; ++i) {
            if (parse) {
                left[i] = in.strNonNull();
                right[i] = in.strNonNull();
            } else {
                ints[i] = in.i32();
                doubles[i] = Family4.f64(in);
            }
        }
        in.end();
        final int[] at = {0};
        Family4.each(at, () -> {
            final FormatUtil format = new FormatUtil();
            for (int i = 0; i < n; ++i) {
                at[0] = i;
                if (parse) {
                    ints[i] = format.parseInt(left[i]);
                    doubles[i] = format.parseDouble(right[i]);
                } else {
                    left[i] = format.format(ints[i]);
                    right[i] = format.format(doubles[i]);
                }
            }
        });
        for (int i = 0; i < n; ++i) {
            if (parse) {
                out.i32(ints[i]);
                Family4.f64(out, doubles[i]);
            } else {
                out.str(left[i]);
                out.str(right[i]);
            }
        }
        return Status.OK;
    }
}
