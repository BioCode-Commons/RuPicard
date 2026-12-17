package org.rupicard.boot.svc;

import org.rupicard.boot.In;
import org.rupicard.boot.Out;
import org.rupicard.boot.ProtocolError;
import org.rupicard.boot.Status;
import org.rupicard.boot.Stock;

/**
 * MATH: u8 function, for POW u8 shape and the constant argument of its shape (f64), i32 n, then one
 * or two columns of f64; n x f64. It is {@code Math}, whose results the JIT's intrinsics make, and
 * not {@code StrictMath}. Nothing here raises.
 */
final class Family4Math {
    private Family4Math() {}

    static final int EXP = 0;
    static final int LOG = 1;
    static final int LOG10 = 2;
    static final int LOG1P = 3;
    static final int POW = 4;
    static final int SIN = 5;
    static final int COS = 6;
    static final int ATAN = 7;
    static final int TAN = 8;
    static final int SQRT = 9;
    static final int ROUND = 28;

    static final int TWO_COLUMNS = 0;
    static final int CONSTANT_BASE = 1;
    static final int CONSTANT_EXPONENT = 2;

    static int call(final In in, final Out out) throws Stock.Raised {
        final int function = in.u8();
        if (function > SQRT && function != ROUND) {
            throw new ProtocolError("unknown function " + function);
        }
        final int shape = function == POW ? in.u8() : CONSTANT_EXPONENT;
        if (shape > CONSTANT_EXPONENT) {
            throw new ProtocolError("unknown shape " + shape);
        }
        final double c = function == POW && shape != TWO_COLUMNS ? Family4.f64(in) : 0;
        final int n = Family4.items(in, shape == TWO_COLUMNS ? 16 : 8);
        final double[] x = Family4.f64s(in, n);
        final double[] y = shape == TWO_COLUMNS ? Family4.f64s(in, n) : null;
        in.end();
        final double[] r = new double[n];
        Stock.run(() -> {
            switch (function) {
                case SIN: for (int i = 0; i < n; i++) r[i] = Math.sin(x[i]); break;
                case COS: for (int i = 0; i < n; i++) r[i] = Math.cos(x[i]); break;
                case ATAN: for (int i = 0; i < n; i++) r[i] = Math.atan(x[i]); break;
                case TAN: for (int i = 0; i < n; i++) r[i] = Math.tan(x[i]); break;
                case SQRT: for (int i = 0; i < n; i++) r[i] = Math.sqrt(x[i]); break;
                case EXP: for (int i = 0; i < n; i++) r[i] = Math.exp(x[i]); break;
                case LOG: for (int i = 0; i < n; i++) r[i] = Math.log(x[i]); break;
                case LOG10: for (int i = 0; i < n; i++) r[i] = Math.log10(x[i]); break;
                case LOG1P: for (int i = 0; i < n; i++) r[i] = Math.log1p(x[i]); break;
                case ROUND: for (int i = 0; i < n; i++) r[i] = Math.round(x[i]); break;
                default:
                    switch (shape) {
                        case TWO_COLUMNS: for (int i = 0; i < n; i++) r[i] = Math.pow(x[i], y[i]); break;
                        case CONSTANT_BASE: for (int i = 0; i < n; i++) r[i] = Math.pow(c, x[i]); break;
                        default: for (int i = 0; i < n; i++) r[i] = Math.pow(x[i], c);
                    }
            }
        });
        for (final double d : r) {
            Family4.f64(out, d);
        }
        return Status.OK;
    }
}
