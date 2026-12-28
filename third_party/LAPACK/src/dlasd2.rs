//! DLASD2, Reference-LAPACK/lapack 6ec7f2bc4ecf. See LICENSE.txt.
use crate::{dgesdd::EPS, dlamrg::dlamrg, dlapy2::dlapy2, dlasdq::fits, rotations::drot};

// The source stores one-based permutations. Convert only at slice access.
#[inline]
fn at(row: usize, col: usize, ld: usize) -> usize {
    (col - 1) * ld + (row - 1)
}

// Undo DLAMRG, each child's local sorting permutation and the one-place
// right shift of the first child's values. U and VT were never shifted.
#[inline]
fn original(j: usize, nlp1: usize, idx: &[usize], idxq: &[usize]) -> usize {
    let i = idxq[idx[j - 1]];
    if i <= nlp1 { i - 1 } else { i }
}

/// Merge the two scaled bidiagonal subproblems supplied by DLASD1 and
/// deflate small update components and close singular values. Returns K,
/// the order of the secular equation that still needs to be solved.
///
/// N = NL + NR + 1, M = N + SQRE. U and U2 are column-major N-by-N
/// blocks and VT and VT2 are M-by-M. Supply M entries of Z, N of D,
/// DSIGMA and each index array, and max(N,4) of COLTYP. IDXQ contains
/// each child's one-based permutation on either side of the separator.
/// The caller owns the workspace so that all levels can reuse it.
#[expect(
    clippy::too_many_arguments,
    reason = "Preserve DLASD2's argument order and caller-owned workspace"
)]
pub fn dlasd2(
    nl: usize,
    nr: usize,
    sqre: bool,
    d: &mut [f64],
    z: &mut [f64],
    alpha: f64,
    beta: f64,
    u: &mut [f64],
    ldu: usize,
    vt: &mut [f64],
    ldvt: usize,
    dsigma: &mut [f64],
    u2: &mut [f64],
    ldu2: usize,
    vt2: &mut [f64],
    ldvt2: usize,
    idxp: &mut [usize],
    idx: &mut [usize],
    idxc: &mut [usize],
    idxq: &mut [usize],
    coltyp: &mut [usize],
) -> Result<usize, &'static str> {
    if nl == 0 {
        return Err("DLASD2 requires NL >= 1.");
    }
    if nr == 0 {
        return Err("DLASD2 requires NR >= 1.");
    }
    let n = nl
        .checked_add(nr)
        .and_then(|v| v.checked_add(1))
        .filter(|&v| v <= i32::MAX as usize - usize::from(sqre))
        .ok_or("DLASD2 dimensions exceed the LAPACK integer range.")?;
    let m = n + usize::from(sqre);
    if !fits(n, ldu, u.len()) {
        return Err("DLASD2 requires an N-by-N U block.");
    }
    if !fits(m, ldvt, vt.len()) {
        return Err("DLASD2 requires an M-by-M VT block.");
    }
    if !fits(n, ldu2, u2.len()) {
        return Err("DLASD2 requires an N-by-N U2 block.");
    }
    if !fits(m, ldvt2, vt2.len()) {
        return Err("DLASD2 requires an M-by-M VT2 block.");
    }
    if d.len() < n || z.len() < m || dsigma.len() < n {
        return Err("DLASD2 requires N entries of D and DSIGMA and M entries of Z.");
    }
    if idxp.len() < n
        || idx.len() < n
        || idxc.len() < n
        || idxq.len() < n
        || coltyp.len() < n.max(4)
    {
        return Err("DLASD2 integer workspace is too short.");
    }
    let nlp1 = nl + 1;
    let nlp2 = nl + 2;
    if idxq[..nl].iter().any(|&i| i == 0 || i > nl)
        || idxq[nlp1..n].iter().any(|&i| i == 0 || i > nr)
    {
        return Err("DLASD2 expects one-based local indices in each half of IDXQ.");
    }

    // Reserve the first slot for the special zero in the secular equation.
    let z1 = alpha * vt[at(nlp1, nlp1, ldvt)];
    z[0] = z1;
    for i in (1..=nl).rev() {
        z[i] = alpha * vt[at(i, nlp1, ldvt)];
        d[i] = d[i - 1];
        idxq[i] = idxq[i - 1] + 1;
    }
    for i in nlp2..=m {
        z[i - 1] = beta * vt[at(i, nlp2, ldvt)];
    }
    coltyp[1..nlp1].fill(1);
    coltyp[nlp1..n].fill(2);
    for i in &mut idxq[nlp1..n] {
        *i += nlp1;
    }

    // DSIGMA, the first column of U2 and IDXC temporarily hold the
    // independently ordered children.
    for i in 2..=n {
        let source = idxq[i - 1] - 1;
        dsigma[i - 1] = d[source];
        u2[i - 1] = z[source];
        idxc[i - 1] = coltyp[source];
    }
    dlamrg(nl, nr, &dsigma[1..n], 1, 1, &mut idx[1..n])?;
    for i in 2..=n {
        let source = idx[i - 1];
        d[i - 1] = dsigma[source];
        z[i - 1] = u2[source];
        coltyp[i - 1] = idxc[source];
    }

    let tol = alpha.abs().max(beta.abs());
    let tol = 8.0 * EPS * d[n - 1].abs().max(tol);
    // A pending nondeflated value can be separated from the next one
    // by any number of tiny Z components. Keep JPREV across those gaps.
    let mut k = 1usize;
    let mut k2 = n + 1;
    let mut jprev = 0usize;
    for j in 2..=n {
        if z[j - 1].abs() <= tol {
            k2 -= 1;
            idxp[k2 - 1] = j;
            coltyp[j - 1] = 4;
            continue;
        }
        if jprev != 0 {
            if (d[j - 1] - d[jprev - 1]).abs() <= tol {
                let s = z[jprev - 1];
                let c = z[j - 1];
                let tau = dlapy2(c, s);
                let c = c / tau;
                let s = -s / tau;
                z[j - 1] = tau;
                z[jprev - 1] = 0.0;

                let idxjp = original(jprev, nlp1, idx, idxq);
                let idxj = original(j, nlp1, idx, idxq);
                for i in 1..=n {
                    let x = at(i, idxjp, ldu);
                    let y = at(i, idxj, ldu);
                    (u[x], u[y]) = drot(u[x], u[y], c, s);
                }
                for i in 1..=m {
                    let x = at(idxjp, i, ldvt);
                    let y = at(idxj, i, ldvt);
                    (vt[x], vt[y]) = drot(vt[x], vt[y], c, s);
                }
                if coltyp[j - 1] != coltyp[jprev - 1] {
                    coltyp[j - 1] = 3;
                }
                coltyp[jprev - 1] = 4;
                k2 -= 1;
                idxp[k2 - 1] = jprev;
            } else {
                k += 1;
                u2[k - 1] = z[jprev - 1];
                dsigma[k - 1] = d[jprev - 1];
                idxp[k - 1] = jprev;
            }
        }
        jprev = j;
    }
    if jprev != 0 {
        k += 1;
        u2[k - 1] = z[jprev - 1];
        dsigma[k - 1] = d[jprev - 1];
        idxp[k - 1] = jprev;
    }

    // Group columns into upper, lower, dense and deflated blocks for
    // DLASD3. The poles in DSIGMA keep the IDXP order, not this grouping.
    let mut ctot = [0usize; 4];
    for &ct in &coltyp[1..n] {
        ctot[ct - 1] += 1;
    }
    let mut psm = [2usize; 4];
    for i in 1..4 {
        psm[i] = psm[i - 1] + ctot[i - 1];
    }
    for j in 2..=n {
        let jp = idxp[j - 1];
        let ct = coltyp[jp - 1];
        idxc[psm[ct - 1] - 1] = j;
        psm[ct - 1] += 1;
    }
    for j in 2..=n {
        dsigma[j - 1] = d[idxp[j - 1] - 1];
        let idxj = original(idxp[idxc[j - 1] - 1], nlp1, idx, idxq);
        let src = at(1, idxj, ldu);
        let dst = at(1, j, ldu2);
        u2[dst..dst + n].copy_from_slice(&u[src..src + n]);
        for i in 1..=m {
            vt2[at(j, i, ldvt2)] = vt[at(idxj, i, ldvt)];
        }
    }

    dsigma[0] = 0.0;
    let hlftol = tol / 2.0;
    if dsigma[1].abs() <= hlftol {
        dsigma[1] = hlftol;
    }
    let (mut c, mut s) = (1.0, 0.0);
    if m > n {
        z[0] = dlapy2(z1, z[m - 1]);
        if z[0] <= tol {
            z[0] = tol;
        } else {
            c = z1 / z[0];
            s = z[m - 1] / z[0];
        }
    } else {
        z[0] = if z1.abs() <= tol { tol } else { z1 };
    }
    z[1..k].copy_from_slice(&u2[1..k]);
    u2[..n].fill(0.0);
    u2[nlp1 - 1] = 1.0;
    if m > n {
        for i in 1..=nlp1 {
            vt[at(m, i, ldvt)] = -s * vt[at(nlp1, i, ldvt)];
            vt2[at(1, i, ldvt2)] = c * vt[at(nlp1, i, ldvt)];
        }
        for i in nlp2..=m {
            vt2[at(1, i, ldvt2)] = s * vt[at(m, i, ldvt)];
            vt[at(m, i, ldvt)] = c * vt[at(m, i, ldvt)];
        }
        for i in 1..=m {
            vt2[at(m, i, ldvt2)] = vt[at(m, i, ldvt)];
        }
    } else {
        for i in 1..=m {
            vt2[at(1, i, ldvt2)] = vt[at(nlp1, i, ldvt)];
        }
    }

    if n > k {
        d[k..n].copy_from_slice(&dsigma[k..n]);
        for j in k + 1..=n {
            let src = at(1, j, ldu2);
            let dst = at(1, j, ldu);
            u[dst..dst + n].copy_from_slice(&u2[src..src + n]);
        }
        for j in 1..=m {
            let src = at(k + 1, j, ldvt2);
            let dst = at(k + 1, j, ldvt);
            vt[dst..dst + n - k].copy_from_slice(&vt2[src..src + n - k]);
        }
    }
    coltyp[..4].copy_from_slice(&ctot);
    Ok(k)
}
