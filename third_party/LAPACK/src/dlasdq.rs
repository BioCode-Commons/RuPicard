//! DLASDQ for the upper bidiagonal problems passed by DLASD0, NCC = 0.
//! Reference-LAPACK/lapack 6ec7f2bc4ecf, SRC/dlasdq.f. See LICENSE.txt.
use crate::{
    dbdsqr::{self, Vectors},
    rotations::dlartg,
};

pub(super) fn fits(order: usize, ld: usize, len: usize) -> bool {
    ld >= order
        && ld <= i32::MAX as usize
        && (order - 1)
            .checked_mul(ld)
            .and_then(|k| k.checked_add(order))
            .is_some_and(|k| k <= len)
}

pub(super) fn check(
    sqre: bool,
    n: usize,
    ne: usize,
    nu: usize,
    ldu: usize,
    nvt: usize,
    ldvt: usize,
) -> Result<(), &'static str> {
    if n > i32::MAX as usize - usize::from(sqre) {
        return Err("Bidiagonal dimensions exceed the LAPACK integer range.");
    }
    if n == 0 {
        return Ok(());
    }
    let m = n + usize::from(sqre);
    if ne < m - 1 {
        return Err("Bidiagonal E must have at least N + SQRE - 1 entries.");
    }
    if !fits(n, ldu, nu) {
        return Err("U does not contain the requested column-major block.");
    }
    if !fits(m, ldvt, nvt) {
        return Err("VT does not contain the requested column-major block.");
    }
    Ok(())
}

/// Solve an N-by-(N+SQRE) upper bidiagonal problem. N is the length of D.
/// U and VT are column-major diagonal blocks of orders N and N+SQRE with
/// the parent leading dimensions. Initialize both to identities for the
/// singular vectors. On return the singular values in D are ascending.
pub fn dlasdq(
    sqre: bool,
    d: &mut [f64],
    e: &mut [f64],
    u: &mut [f64],
    ldu: usize,
    vt: &mut [f64],
    ldvt: usize,
) -> Result<(), &'static str> {
    if solve(sqre, d, e, u, ldu, vt, ldvt)? != 0 {
        return Err("DBDSQR did not converge.");
    }
    Ok(())
}

/// Preserve the positive INFO count for the DLASD0 driver.
pub(super) fn solve(
    sqre: bool,
    d: &mut [f64],
    e: &mut [f64],
    u: &mut [f64],
    ldu: usize,
    vt: &mut [f64],
    ldvt: usize,
) -> Result<i32, &'static str> {
    let n = d.len();
    check(sqre, n, e.len(), u.len(), ldu, vt.len(), ldvt)?;
    if n == 0 {
        return Ok(0);
    }
    let m = n + usize::from(sqre);
    let mut v = Vectors {
        n,
        m,
        u,
        ldu,
        vt,
        ldvt,
    };
    if sqre {
        // Right rotations turn the wide upper bidiagonal into a square
        // lower bidiagonal. The final rotation also touches VT row N+1.
        for i in 0..n {
            let (cs, sn, r) = dlartg(d[i], e[i]);
            d[i] = r;
            if i + 1 < n {
                let next = d[i + 1];
                e[i] = sn * next;
                d[i + 1] = cs * next;
            } else {
                e[i] = 0.0;
            }
            v.rows::<false>(i, cs, sn);
        }
        // Rotate back to a square upper bidiagonal, now acting on U.
        for i in 0..n - 1 {
            let (cs, sn, r) = dlartg(d[i], e[i]);
            d[i] = r;
            let next = d[i + 1];
            e[i] = sn * next;
            d[i + 1] = cs * next;
            v.columns::<false>(i, cs, sn);
        }
    }
    let info = dbdsqr::upper(d, e, &mut v);
    // DLASDQ runs its own selection pass before it returns INFO.
    v.select(d, true);
    Ok(info)
}
