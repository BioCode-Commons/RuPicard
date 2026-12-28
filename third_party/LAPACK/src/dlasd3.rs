//! DLASD3, Reference-LAPACK/lapack 6ec7f2bc4ecf. See LICENSE.txt.
use crate::{dgebd2::dnrm2, dlascl::dlascl, dlasd4::dlasd4, dlasdq::fits};

// DLASD3 uses only DGEMM('N','N') with alpha=1, beta=0 or 1. The
// submatrices retain their parent leading dimensions and starting offsets.
// Accumulate a column at a time in the reference BLAS J,L,I order.
fn dgemm<const ADD: bool>(
    m: usize,
    n: usize,
    k: usize,
    (a, lda, start_a): (&[f64], usize, usize),
    (b, ldb, start_b): (&[f64], usize, usize),
    (c, ldc, start_c): (&mut [f64], usize, usize),
) {
    for j in 0..n {
        let cj = start_c + j * ldc;
        let column = &mut c[cj..cj + m];
        if !ADD {
            column.fill(0.0);
        }
        for l in 0..k {
            let temp = b[start_b + j * ldb + l];
            let al = start_a + l * lda;
            for (out, &x) in column.iter_mut().zip(&a[al..al + m]) {
                *out += temp * x;
            }
        }
    }
}

/// Solve the K active poles left by DLASD2 and update the singular vectors.
/// All matrices are column-major, with N=NL+NR+1 and M=N+SQRE. The caller
/// supplies the one-based IDXC permutation, the four COLTYP counts as CTOT
/// and a K-by-K workspace Q. The remaining deflated vectors stay in place.
/// Returns INFO, propagating nonconvergence of a secular root to DLASD1.
#[expect(
    clippy::too_many_arguments,
    reason = "Preserve DLASD3's argument order and caller-owned workspace"
)]
pub fn dlasd3(
    nl: usize,
    nr: usize,
    sqre: bool,
    k: usize,
    d: &mut [f64],
    q: &mut [f64],
    ldq: usize,
    dsigma: &[f64],
    u: &mut [f64],
    ldu: usize,
    u2: &[f64],
    ldu2: usize,
    vt: &mut [f64],
    ldvt: usize,
    vt2: &mut [f64],
    ldvt2: usize,
    idxc: &[usize],
    ctot: &[usize],
    z: &mut [f64],
) -> Result<i32, &'static str> {
    if nl == 0 || nr == 0 {
        return Err("DLASD3 requires NL >= 1 and NR >= 1.");
    }
    let n = nl
        .checked_add(nr)
        .and_then(|v| v.checked_add(1))
        .filter(|&v| v <= i32::MAX as usize - usize::from(sqre))
        .ok_or("DLASD3 dimensions exceed the LAPACK integer range.")?;
    let m = n + usize::from(sqre);
    let nlp1 = nl + 1;
    if k == 0 || k > n {
        return Err("DLASD3 requires 1 <= K <= N.");
    }
    if !fits(k, ldq, q.len())
        || !fits(n, ldu, u.len())
        || !fits(n, ldu2, u2.len())
        || !fits(m, ldvt, vt.len())
        || !fits(m, ldvt2, vt2.len())
    {
        return Err("DLASD3 requires valid Q, U, U2, VT and VT2 matrix blocks.");
    }
    if d.len() < k || dsigma.len() < k || z.len() < k {
        return Err("DLASD3 requires K entries in D, DSIGMA and Z.");
    }
    if k == 1 {
        d[0] = z[0].abs();
        for j in 0..m {
            vt[j * ldvt] = vt2[j * ldvt2];
        }
        if z[0] > 0.0 {
            u[..n].copy_from_slice(&u2[..n]);
        } else {
            for i in 0..n {
                u[i] = -u2[i];
            }
        }
        return Ok(0);
    }
    if idxc.len() < k || idxc[1..k].iter().any(|&j| j == 0 || j > k) {
        return Err("DLASD3 needs one-based IDXC entries for the active poles.");
    }
    if ctot.len() < 4
        || ctot[..3].iter().try_fold(1usize, |s, &x| s.checked_add(x)) != Some(k)
        || ctot[3] != n - k
    {
        return Err("DLASD3 needs the four column counts from DLASD2.");
    }
    let (upper, lower, dense) = (ctot[0], ctot[1], ctot[2]);
    let z = &mut z[..k];
    q[..k].copy_from_slice(z);
    let rho = dnrm2(z);
    dlascl(rho, 1.0, z)?;
    let rho = rho * rho;
    for (j, root) in d[..k].iter_mut().enumerate() {
        let (sigma, info) = dlasd4(
            j + 1,
            &dsigma[..k],
            z,
            &mut u[j * ldu..],
            rho,
            &mut vt[j * ldvt..],
        )?;
        *root = sigma;
        if info != 0 {
            return Ok(info);
        }
    }

    // Rebuild the updating vector from the factored root differences.
    // Each product skips the pole at I, retaining both ordered divisions.
    for i in 0..k {
        let mut value = u[(k - 1) * ldu + i] * vt[(k - 1) * ldvt + i];
        for j in 0..i {
            value *= u[j * ldu + i] * vt[j * ldvt + i]
                / (dsigma[i] - dsigma[j])
                / (dsigma[i] + dsigma[j]);
        }
        for j in i..k - 1 {
            value *= u[j * ldu + i] * vt[j * ldvt + i]
                / (dsigma[i] - dsigma[j + 1])
                / (dsigma[i] + dsigma[j + 1]);
        }
        z[i] = value.abs().sqrt().copysign(q[i]);
    }

    // Normalize each left singular vector and permute into the grouped
    // column order. Keep the right-vector numerators in VT for the next pass.
    for i in 0..k {
        let left = &mut u[i * ldu..][..k];
        let right = &mut vt[i * ldvt..][..k];
        right[0] = z[0] / left[0] / right[0];
        left[0] = -1.0;
        for j in 1..k {
            right[j] = z[j] / left[j] / right[j];
            left[j] = dsigma[j] * right[j];
        }
        let norm = dnrm2(left);
        q[i * ldq] = left[0] / norm;
        for j in 1..k {
            q[i * ldq + j] = left[idxc[j] - 1] / norm;
        }
    }
    let dense_start = 1 + upper + lower;
    if k == 2 {
        dgemm::<false>(n, k, k, (u2, ldu2, 0), (q, ldq, 0), (u, ldu, 0));
    } else {
        if upper != 0 {
            dgemm::<false>(nl, k, upper, (u2, ldu2, ldu2), (q, ldq, 1), (u, ldu, 0));
        } else if dense == 0 {
            for j in 0..k {
                u[j * ldu..][..nl].copy_from_slice(&u2[j * ldu2..][..nl]);
            }
        }
        if dense != 0 {
            let left = (u2, ldu2, dense_start * ldu2);
            let right = (&*q, ldq, dense_start);
            if upper != 0 {
                dgemm::<true>(nl, k, dense, left, right, (u, ldu, 0));
            } else {
                dgemm::<false>(nl, k, dense, left, right, (u, ldu, 0));
            }
        }
        for j in 0..k {
            u[j * ldu + nl] = q[j * ldq];
        }
        dgemm::<false>(
            nr,
            k,
            lower + dense,
            (u2, ldu2, nlp1 + (1 + upper) * ldu2),
            (q, ldq, 1 + upper),
            (u, ldu, nlp1),
        );
    }

    // Generate the right vectors in the transposed layout expected by VT.
    for i in 0..k {
        let right = &vt[i * ldvt..][..k];
        let norm = dnrm2(right);
        q[i] = right[0] / norm;
        for j in 1..k {
            q[j * ldq + i] = right[idxc[j] - 1] / norm;
        }
    }
    if k == 2 {
        dgemm::<false>(k, m, k, (q, ldq, 0), (vt2, ldvt2, 0), (vt, ldvt, 0));
        return Ok(0);
    }
    dgemm::<false>(
        k,
        nlp1,
        1 + upper,
        (q, ldq, 0),
        (vt2, ldvt2, 0),
        (vt, ldvt, 0),
    );
    if dense != 0 {
        dgemm::<true>(
            k,
            nlp1,
            dense,
            (q, ldq, dense_start * ldq),
            (vt2, ldvt2, dense_start),
            (vt, ldvt, 0),
        );
    }
    if upper != 0 {
        q.copy_within(..k, upper * ldq);
        for j in nlp1..m {
            vt2[j * ldvt2 + upper] = vt2[j * ldvt2];
        }
    }
    dgemm::<false>(
        k,
        m - nlp1,
        1 + lower + dense,
        (q, ldq, upper * ldq),
        (vt2, ldvt2, nlp1 * ldvt2 + upper),
        (vt, ldvt, nlp1 * ldvt),
    );
    Ok(0)
}
