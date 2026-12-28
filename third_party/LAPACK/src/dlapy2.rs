//! DLAPY2, Reference-LAPACK/lapack 6ec7f2bc4ecf. See LICENSE.txt.

pub(crate) fn dlapy2(x: f64, y: f64) -> f64 {
    // In the reference implementation the second NaN assignment wins.
    if y.is_nan() {
        return y;
    }
    if x.is_nan() {
        return x;
    }
    let w = x.abs().max(y.abs());
    let z = x.abs().min(y.abs());
    if z == 0.0 || w > f64::MAX {
        return w;
    }
    let ratio = z / w;
    w * (1.0 + ratio * ratio).sqrt()
}
