package org.rupicard.boot.svc;

import java.nio.ByteBuffer;
import org.rupicard.boot.Caps;
import org.rupicard.boot.Effects;
import org.rupicard.boot.Family;
import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Stock;

/**
 * Service family 4, Functions (docs/B4-MATH-FAMILY.md of the verify worktree): the JVM's math and
 * the pure helpers of the JDK, HTSJDK and Commons on lists of items, and their few objects with a
 * state behind handles. Each operation has a class of its own, so that a command loads only what it
 * uses.
 *
 * <p>An operation without a state answers one result for each item. If stock's code throws at item
 * k, the answer is EXCEPTION with context k and no results: Rust asks again for the items before it.
 */
public final class Family4 implements Family {
    /** Loaded by {@link org.rupicard.boot.Boot} through its name. */
    public Family4() {}

    static final int MATH = 0;
    static final int COLUMNS = 1;
    static final int TEXT = 2;
    static final int REGEX = 3;
    static final int HASH = 4;
    static final int ORDER = 5;
    static final int BINOMIAL = 6;
    static final int PERMUTATION = 7;
    // 8 is reserved for DECIMAL (L140, L176)
    static final int CIGAR_CLIP = 9;
    static final int DIGEST = 10;
    static final int ORDERS = 11;
    static final int GAUSSIAN = 12;
    static final int METRIC_RATIOS = 13;
    static final int PERCENT_RATIOS = 14;
    static final int FORMAT_NUMBERS = 15;
    static final int RANDOM = 16;
    static final int INTEGER_TEXT = 17;
    static final int PROGRAM_HASH = 18;
    static final int RNA_ORDER = 19;
    static final int PRIORITY_ORDER = 20;
    static final int SORTED_STRINGS = 21;
    static final int MAP_KEYS = 22;

    @Override
    public int call(final int op, final long handle, final In in, final Out out) throws Stock.Raised {
        switch (op) {
            case MATH:
                return Family4Math.call(in, out);
            case COLUMNS:
                return Family4Columns.call(in, out);
            case TEXT:
                return Family4Text.call(in, out);
            case REGEX:
                return Family4Regex.call(in, out);
            case HASH:
                return Family4Hash.hash(in, out);
            case ORDER:
                return Family4Order.call(handle, in, out);
            case BINOMIAL:
                return Family4Binomial.sample(handle, in, out);
            case PERMUTATION:
                return Family4Permutation.next(handle, in, out);
            case CIGAR_CLIP:
                return Family4Cigar.softClipEnd(in, out);
            case DIGEST:
                return Family4Digest.call(handle, in, out);
            case SORTED_STRINGS: {
                final var sorted = new java.util.TreeSet<String>();
                for (final String s : in.strings(false)) sorted.add(s);
                in.end();
                out.i32(sorted.size());
                for (final String s : sorted) out.str(s);
                return org.rupicard.boot.Status.OK;
            }
            case PRIORITY_ORDER:
                return Family4PriorityOrder.call(handle, in, out);
            case RNA_ORDER:
                return Family4RnaOrder.call(handle, in, out);
            case MAP_KEYS:
                return Family4MapKeys.call(handle, in, out);
            case ORDERS:
                return Family4Orders.call(in, out);
            case PERCENT_RATIOS: {
                final int n = items(in, 16);
                final var format = new java.text.DecimalFormat("0.0000%");
                for (int i = 0; i < n; ++i) {
                    final long a = in.i64();
                    final long b = in.i64();
                    out.str(format.format((double) a / (double) b));
                }
                in.end();
                return org.rupicard.boot.Status.OK;
            }
            case METRIC_RATIOS: {
                final int n = items(in, 17);
                final var format = new htsjdk.samtools.util.FormatUtil();
                for (int i = 0; i < n; ++i) {
                    final boolean single = in.u8() != 0;
                    final double a = f64(in);
                    final double b = f64(in);
                    out.str(single ? format.format((float) a / (float) b) : format.format(a / b));
                }
                in.end();
                return org.rupicard.boot.Status.OK;
            }
            case FORMAT_NUMBERS:
                return Family4Numbers.call(in, out);
            case PROGRAM_HASH: {
                final String id = in.strNonNull();
                final String[] keys = in.strings(false);
                final String[] values = in.strings(false);
                in.end();
                if (keys.length != values.length) throw new ProtocolError("unequal PG columns");
                out.i32(Stock.call(() -> {
                    final var pg = new htsjdk.samtools.SAMProgramRecord(id);
                    for (int i = 0; i < keys.length; ++i) pg.setAttribute(keys[i], values[i]);
                    return pg.hashCode();
                }));
                return org.rupicard.boot.Status.OK;
            }
            case INTEGER_TEXT: {
                final String pattern = in.str();
                final int n = items(in, 4);
                final int[] values = new int[n];
                for (int i = 0; i < n; i++) values[i] = in.i32();
                in.end();
                final String[] strings = new String[n];
                final int[] at = {0};
                each(at, () -> {
                    final java.text.NumberFormat fmt = pattern == null
                            ? java.text.NumberFormat.getIntegerInstance() : new java.text.DecimalFormat(pattern);
                    for (; at[0] < n; at[0]++) strings[at[0]] = fmt.format(values[at[0]]);
                });
                for (final String value : strings) out.str(value);
                return org.rupicard.boot.Status.OK;
            }
            case RANDOM:
                return Family4Random.next(handle, in, out);
            case GAUSSIAN:
                return Family4Gaussian.next(handle, in, out);
            default:
                throw new ProtocolError("service 4 has no operation " + op);
        }
    }

    @Override
    public Effects.Effect effect(final int opcode, final In payload) {
        throw new ProtocolError("service 4 has no effects");
    }

    /** The number of items, each of at least {@code minItemBytes}. */
    static int items(final In in, final int minItemBytes) {
        final int n = in.count(minItemBytes);
        if (n > Caps.MAX_RECORDS) {
            throw new ProtocolError(n + " items in one request");
        }
        return n;
    }

    /** How often an operation on an object runs in one request. */
    static int times(final In in) {
        final int n = in.i32();
        if (n < 0 || n > Caps.MAX_RECORDS) {
            throw new ProtocolError(n + " times in one request");
        }
        return n;
    }

    static double f64(final In in) {
        return Double.longBitsToDouble(in.i64());
    }

    static double[] f64s(final In in, final int n) {
        final double[] a = new double[n];
        for (int i = 0; i < n; i++) {
            a[i] = f64(in);
        }
        return a;
    }

    static void f64(final Out out, final double d) {
        out.i64(Double.doubleToRawLongBits(d));
    }

    /** A byte string; length -1 is null. */
    static byte[] bytes(final In in) {
        final int n = in.i32();
        if (n == -1) {
            return null;
        }
        final ByteBuffer b = in.slice(n); // checks the length
        final byte[] a = new byte[n];
        b.get(a);
        return a;
    }

    /**
     * Runs stock's calls on the items of a request. {@code loop} keeps the index of its item in
     * {@code at[0]}, which is the context of what it raises.
     */
    static void each(final int[] at, final Stock.Action loop) throws Stock.Raised {
        try {
            Stock.run(loop);
        } catch (final Stock.Raised e) {
            throw e.at(at[0]);
        }
    }
}
