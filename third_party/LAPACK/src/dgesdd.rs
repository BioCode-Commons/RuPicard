//! Rust implementation of the real square, left-vector path of LAPACK
//! 3.12.1 DGESDD, for MLlib Gram matrices. See LICENSE.txt.
//! Corresponding reference source: Reference-LAPACK/lapack, 6ec7f2bc4ecf.
use crate::{dbdsqr, dgebd2, dlascl::dlascl, dlasd0::dlasd0};

pub(super) const EPS: f64 = f64::EPSILON * 0.5;
/// DBDSDC leaf size returned by ILAENV(9) for the pinned implementation.
pub const SMLSIZ: usize = 25;

/// Takes a square column-major matrix. Returns singular values in descending
/// order and columns of U, using the same QR subproblem cutoff as DBDSDC.
pub fn dgesdd_left(n: usize, mut a: Vec<f64>) -> Result<(Vec<f64>, Vec<f64>), &'static str> {
    if n == 0 || n.checked_mul(n) != Some(a.len()) {
        return Err("DGESDD requires a nonempty square matrix.");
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
    if n <= SMLSIZ {
        dbdsqr::dbdsqr(&mut d, &mut e, &mut u)?;
    } else {
        dbdsdc_upper(&mut d, &mut e, &mut u)?;
    }
    dgebd2::dorm2r(n, &a, &tau, &mut u);
    if norm > 0.0 && norm != scaled {
        for x in &mut d {
            *x *= norm / scaled;
        }
    }
    Ok((d, u))
}

/// DBDSDC UPLO='U', COMPQ='I': scale and split the bidiagonal matrix,
/// solve each block with DLASD0, then sort values and explicit vectors.
/// Only U is returned to DGESDD, but DLASD0 needs both U and VT during
/// secular-equation merges. U must initially be the identity.
fn dbdsdc_upper(d: &mut [f64], e: &mut [f64], u: &mut [f64]) -> Result<(), &'static str> {
    let n = d.len();
    let square = n.checked_mul(n).ok_or("DBDSDC workspace size overflow.")?;
    let work_len = square
        .checked_mul(3)
        .and_then(|x| x.checked_add(2 * n))
        .ok_or("DBDSDC workspace size overflow.")?;
    let mut vt = vec![0.0; square];
    for i in 0..n {
        vt[i * (n + 1)] = 1.0;
    }
    let norm = d
        .iter()
        .chain(e.iter())
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    if norm == 0.0 {
        return Ok(());
    }
    dlascl(norm, 1.0, d)?;
    dlascl(norm, 1.0, e)?;
    // DBDSDC uses 0.9 * DLAMCH('Epsilon'), not machine precision P.
    let eps = 0.9 * EPS;
    for value in d.iter_mut() {
        if value.abs() < eps {
            *value = eps.copysign(*value);
        }
    }
    let mut iwork = vec![0; 8 * n];
    let mut work = vec![0.0; work_len];
    let mut start = 0;
    for i in 0..n - 1 {
        if e[i].abs() < eps || i == n - 2 {
            let end = if i < n - 2 {
                i + 1
            } else if e[i].abs() >= eps {
                n
            } else {
                // A negligible final off-diagonal leaves a 1-by-1 block.
                u[(n - 1) * (n + 1)] = 1.0_f64.copysign(d[n - 1]);
                d[n - 1] = d[n - 1].abs();
                n - 1
            };
            let info = dlasd0(
                false,
                &mut d[start..end],
                &mut e[start..end - 1],
                &mut u[start * (n + 1)..],
                n,
                &mut vt[start * (n + 1)..],
                n,
                SMLSIZ,
                &mut iwork,
                &mut work,
            )?;
            if info != 0 {
                return Err("DBDSDC divide-and-conquer did not converge.");
            }
            start = i + 1;
        }
    }
    dlascl(1.0, norm, d)?;
    // Reference selection sort minimizes vector swaps and preserves its
    // strict comparison when singular values have equal magnitudes.
    for i in 0..n - 1 {
        let mut selected = i;
        for j in i + 1..n {
            if d[j] > d[selected] {
                selected = j;
            }
        }
        if selected != i {
            d.swap(i, selected);
            for row in 0..n {
                u.swap(i * n + row, selected * n + row);
            }
            for col in 0..n {
                vt.swap(col * n + i, col * n + selected);
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::dgesdd_left;

    #[test]
    fn divide_and_conquer_matches_toeplitz_spectrum_and_vectors() {
        // A symmetric tridiagonal with diagonal 3 and off-diagonal 1
        // has known positive eigenvalues 3 + 2*cos(j*pi/(n+1)). This
        // exercises actual merges at the cutoff and multiple tree levels.
        for n in [25, 26, 51, 52, 103] {
            let mut a = vec![0.0; n * n];
            for i in 0..n {
                a[i * n + i] = 3.0;
                if i + 1 < n {
                    a[i * n + i + 1] = 1.0;
                    a[(i + 1) * n + i] = 1.0;
                }
            }
            let (s, u) = dgesdd_left(n, a).expect("finite Toeplitz SVD");
            let bound = 100.0 * n as f64 * f64::EPSILON;
            for j in 0..n {
                let exact =
                    3.0 + 2.0 * (((j + 1) as f64 * std::f64::consts::PI) / (n + 1) as f64).cos();
                assert!((s[j] - exact).abs() < bound, "n={n}, j={j}");
                for i in 0..n {
                    let mut product = 3.0 * u[j * n + i];
                    if i > 0 {
                        product += u[j * n + i - 1];
                    }
                    if i + 1 < n {
                        product += u[j * n + i + 1];
                    }
                    assert!((product - s[j] * u[j * n + i]).abs() < bound);
                }
                for k in 0..n {
                    let dot: f64 = (0..n).map(|i| u[j * n + i] * u[k * n + i]).sum();
                    let target = if j == k { 1.0 } else { 0.0 };
                    assert!((dot - target).abs() < bound);
                }
            }
        }
    }

    #[test]
    fn divide_and_conquer_handles_split_blocks_and_extreme_scales() {
        let n = 52;
        for scale in [0.0, 1.0e-200, 1.0, 1.0e200] {
            let mut a = vec![0.0; n * n];
            for i in 0..n {
                a[i * (n + 1)] = if i % 2 == 0 { scale } else { -3.0 * scale };
            }
            let (s, u) = dgesdd_left(n, a).expect("split diagonal SVD");
            assert!(u.iter().all(|x| x.is_finite()));
            for (i, &value) in s.iter().enumerate() {
                let expected = if i < n / 2 { 3.0 * scale } else { scale };
                if scale == 0.0 {
                    assert_eq!(value, expected);
                } else {
                    assert!((value / expected - 1.0).abs() < 10.0 * f64::EPSILON);
                }
            }
        }
    }
}
