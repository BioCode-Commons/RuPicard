package org.rupicard.boot.svc;

import htsjdk.samtools.util.CoordMath;
import htsjdk.samtools.util.QualityUtil;
import htsjdk.samtools.util.SequenceUtil;
import htsjdk.samtools.util.StringUtil;
import java.nio.ByteBuffer;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;

/** COLUMNS: u8 call, i32 n, then its arguments, one column after the other; n results of fixed width. */
final class Family4Columns {
    private Family4Columns() {}

    static final int PHRED_SCORE = 0;
    static final int ERROR_PROBABILITY = 1;
    static final int CYCLE = 2;
    static final int END = 3;
    static final int BISULFITE_BASES_EQUAL = 4;
    static final int UPPER_CASE = 5;

    /** Bytes of the arguments of one item. */
    private static final int[] WIDTH = {8, 4, 9, 8, 3, 1};

    static int call(final In in, final Out out) throws Stock.Raised {
        final int call = in.u8();
        if (call > UPPER_CASE) {
            throw new ProtocolError("unknown column operation " + call);
        }
        final int n = Family4.items(in, WIDTH[call]);
        final int[] at = new int[1];
        switch (call) {
            case PHRED_SCORE: {
                final double[] p = Family4.f64s(in, n);
                in.end();
                final int[] r = new int[n];
                Family4.each(at, () -> {
                    for (; at[0] < n; at[0]++) {
                        r[at[0]] = QualityUtil.getPhredScoreFromErrorProbability(p[at[0]]);
                    }
                });
                return i32s(out, r);
            }
            case ERROR_PROBABILITY: {
                final int[] score = i32s(in, n);
                in.end();
                final double[] r = new double[n];
                Family4.each(at, () -> {
                    for (; at[0] < n; at[0]++) {
                        r[at[0]] = QualityUtil.getErrorProbabilityFromPhredScore(score[at[0]]);
                    }
                });
                for (final double d : r) {
                    Family4.f64(out, d);
                }
                return Status.OK;
            }
            case CYCLE: {
                final boolean[] negative = bools(in, n);
                final int[] length = i32s(in, n);
                final int[] index = i32s(in, n);
                in.end();
                final int[] r = new int[n];
                Family4.each(at, () -> {
                    for (; at[0] < n; at[0]++) {
                        r[at[0]] = CoordMath.getCycle(negative[at[0]], length[at[0]], index[at[0]]);
                    }
                });
                return i32s(out, r);
            }
            case END: {
                final int[] start = i32s(in, n);
                final int[] length = i32s(in, n);
                in.end();
                final int[] r = new int[n];
                Family4.each(at, () -> {
                    for (; at[0] < n; at[0]++) {
                        r[at[0]] = CoordMath.getEnd(start[at[0]], length[at[0]]);
                    }
                });
                return i32s(out, r);
            }
            case BISULFITE_BASES_EQUAL: {
                final boolean[] negative = bools(in, n);
                final byte[] read = i8s(in, n);
                final byte[] reference = i8s(in, n);
                in.end();
                final boolean[] r = new boolean[n];
                Family4.each(at, () -> {
                    for (; at[0] < n; at[0]++) {
                        r[at[0]] = SequenceUtil.bisulfiteBasesEqual(negative[at[0]], read[at[0]], reference[at[0]]);
                    }
                });
                for (final boolean b : r) {
                    out.bool(b);
                }
                return Status.OK;
            }
            default: {
                final byte[] b = i8s(in, n);
                in.end();
                final byte[] r = new byte[n];
                Family4.each(at, () -> {
                    for (; at[0] < n; at[0]++) {
                        r[at[0]] = StringUtil.toUpperCase(b[at[0]]);
                    }
                });
                out.bytes(r);
                return Status.OK;
            }
        }
    }

    private static int[] i32s(final In in, final int n) {
        final int[] a = new int[n];
        for (int i = 0; i < n; i++) {
            a[i] = in.i32();
        }
        return a;
    }

    private static int i32s(final Out out, final int[] a) {
        for (final int v : a) {
            out.i32(v);
        }
        return Status.OK;
    }

    private static byte[] i8s(final In in, final int n) {
        final ByteBuffer b = in.slice(n); // checks the length
        final byte[] a = new byte[n];
        b.get(a);
        return a;
    }

    private static boolean[] bools(final In in, final int n) {
        final boolean[] a = new boolean[n];
        for (int i = 0; i < n; i++) {
            a[i] = in.bool();
        }
        return a;
    }
}
