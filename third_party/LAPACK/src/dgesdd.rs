//! Rust implementation of the real square, left-vector path of LAPACK
//! 3.12.1 DGESDD, for MLlib Gram matrices. See LICENSE.txt.
//! Corresponding reference source: Reference-LAPACK/lapack, 6ec7f2bc4ecf.
use crate::{dbdsqr, dgebd2};

pub(super) const EPS: f64 = f64::EPSILON * 0.5;
/// DBDSDC leaf size returned by ILAENV(9) for the pinned implementation.
pub const SMLSIZ: usize = 25;

/// Takes a square column-major matrix. Returns singular values in descending
/// order and columns of U, using the same QR subproblem cutoff as DBDSDC.
pub fn dgesdd_left(n: usize, mut a: Vec<f64>) -> Result<(Vec<f64>, Vec<f64>), &'static str> {
    if n == 0 || n.checked_mul(n) != Some(a.len()) {
        return Err("DGESDD requires a nonempty square matrix.");
    }
    if n > SMLSIZ {
        return Err("DBDSDC divide-and-conquer is required above 25 columns.");
    }
    if a.iter().any(|x| !x.is_finite()) {
        return Err("DGESDD requires finite input.");
    }
    if n == 1 {
        return Ok((vec![a[0].abs()], vec![1.0_f64.copysign(a[0])]));
    }
    let small = f64::MIN_POSITIVE.sqrt() / f64::EPSILON;
    let norm = a.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    let scaled = norm.clamp(small, 1.0 / small);
    if norm > 0.0 && norm != scaled {
        for x in &mut a {
            *x *= scaled / norm;
        }
    }
    let (mut d, mut e, tau) = dgebd2::dgebd2(n, &mut a);
    let mut u = vec![0.0; n * n];
    for j in 0..n {
        u[j * n + j] = 1.0;
    }
    dbdsqr::dbdsqr(&mut d, &mut e, &mut u)?;
    dgebd2::dorm2r(n, &a, &tau, &mut u);
    if norm > 0.0 && norm != scaled {
        for x in &mut d {
            *x *= norm / scaled;
        }
    }
    Ok((d, u))
}
