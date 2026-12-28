//! DLASD1, Reference-LAPACK/lapack 6ec7f2bc4ecf. See LICENSE.txt.
use crate::{dlamrg::dlamrg, dlascl::dlascl, dlasd2::dlasd2, dlasd3::dlasd3, dlasdq::fits};

/// Check the maximum workspace needed by a merge, before changing D.
pub(super) fn check_work(
    n: usize,
    m: usize,
    iwork: usize,
    work: usize,
) -> Result<(), &'static str> {
    if n.checked_mul(4).is_none_or(|count| count > iwork) {
        return Err("DLASD1 requires 4*N integer workspace entries.");
    }
    let required = m
        .checked_mul(3)
        .and_then(|v| v.checked_add(2))
        .and_then(|v| v.checked_mul(m));
    if required.is_none_or(|count| count > work) {
        return Err("DLASD1 requires 3*M*M+2*M real workspace entries.");
    }
    Ok(())
}

/// Merge two neighboring upper bidiagonal subproblems. ALPHA and BETA
/// receive the scaled separator values. On return D[IDXQ-1] is ascending
/// and the last deflated columns and rows of U and VT stay in place.
/// The workspace is shared by all levels of DLASD0. Returns INFO.
#[expect(
    clippy::too_many_arguments,
    reason = "Preserve DLASD1's argument order and mutable workspace"
)]
pub fn dlasd1(
    nl: usize,
    nr: usize,
    sqre: bool,
    d: &mut [f64],
    alpha: &mut f64,
    beta: &mut f64,
    u: &mut [f64],
    ldu: usize,
    vt: &mut [f64],
    ldvt: usize,
    idxq: &mut [usize],
    iwork: &mut [usize],
    work: &mut [f64],
) -> Result<i32, &'static str> {
    if nl == 0 || nr == 0 {
        return Err("DLASD1 requires NL >= 1 and NR >= 1.");
    }
    let n = nl
        .checked_add(nr)
        .and_then(|v| v.checked_add(1))
        .filter(|&v| v <= i32::MAX as usize - usize::from(sqre))
        .ok_or("DLASD1 dimensions exceed the LAPACK integer range.")?;
    let m = n + usize::from(sqre);
    if !fits(n, ldu, u.len()) || !fits(m, ldvt, vt.len()) {
        return Err("DLASD1 requires valid U and VT matrix blocks.");
    }
    if d.len() < n || idxq.len() < n {
        return Err("DLASD1 requires N entries in D and IDXQ.");
    }
    check_work(n, m, iwork.len(), work.len())?;
    let d = &mut d[..n];
    let (z, rest) = work.split_at_mut(m);
    let (dsigma, rest) = rest.split_at_mut(n);
    let (u2, rest) = rest.split_at_mut(n * n);
    let (vt2, q) = rest.split_at_mut(m * m);
    let (idx, rest) = iwork.split_at_mut(n);
    let (idxc, rest) = rest.split_at_mut(n);
    let (types, idxp) = rest.split_at_mut(n);

    let mut orgnrm = alpha.abs().max(beta.abs());
    d[nl] = 0.0;
    for &v in &*d {
        if v.abs() > orgnrm {
            orgnrm = v.abs();
        }
    }
    dlascl(orgnrm, 1.0, d)?;
    *alpha /= orgnrm;
    *beta /= orgnrm;

    // At N=3 the fourth count returned by DLASD2 overlaps IDXP(1)
    // in the Fortran workspace. IDXP(1) is unused by the permutation.
    let mut small = [0; 4];
    let coltyp = if n == 3 { &mut small[..] } else { &mut *types };
    let k = dlasd2(
        nl, nr, sqre, d, z, *alpha, *beta, u, ldu, vt, ldvt, dsigma, u2, n, vt2, m, idxp, idx,
        idxc, idxq, coltyp,
    )?;
    let counts = if n == 3 {
        types.copy_from_slice(&small[..3]);
        idxp[0] = small[3];
        &small[..]
    } else {
        &types[..4]
    };
    let info = dlasd3(
        nl, nr, sqre, k, d, q, k, dsigma, u, ldu, u2, n, vt, ldvt, vt2, m, idxc, counts, z,
    )?;
    if info != 0 {
        return Ok(info);
    }
    dlascl(1.0, orgnrm, d)?;
    dlamrg(k, n - k, d, 1, -1, idxq)?;
    Ok(0)
}
