//! RawSingularValue.doDecompose from ojAlgo 44.0.0, real factors only.
//! Derived from Optimatika's implementation. See ../LICENSE.txt.
use crate::{Bidiagonal, diagonal::hypot};

fn axpy(y: &mut [f64], a: f64, x: &[f64]) {
    for (out, &value) in y.iter_mut().zip(x) {
        *out += a * value;
    }
}

fn apply(columns: &mut [Vec<f64>], k: usize, first: usize) {
    let (before, rest) = columns.split_at_mut(k + 1);
    let pivot = &before[k][first..];
    for column in rest {
        let dest = &mut column[first..];
        // DOT then AXPY, in row order, with one division per column.
        let dot = pivot
            .iter()
            .zip(&*dest)
            .fold(0.0, |sum, (a, b)| sum + a * b);
        axpy(dest, -(dot / pivot[0]), pivot);
    }
}

fn reflector(column: &mut [f64]) -> f64 {
    let mut norm = column.iter().copied().fold(0.0, hypot);
    if norm != 0.0 {
        if column[0] < 0.0 {
            norm = -norm;
        }
        for x in column.iter_mut() {
            *x /= norm;
        }
        column[0] += 1.0;
    }
    -norm
}

pub(crate) fn doDecompose(input: &[Vec<f64>]) -> Bidiagonal {
    let (rows, cols) = (input.len(), input[0].len());
    let (m, n) = (rows.max(cols), rows.min(cols));
    let mut ut = if rows < cols {
        input.to_vec()
    } else {
        crate::singular_value::transpose(input)
    };
    let mut vt = vec![vec![0.0; n]; n];
    let mut s = vec![0.0; n];
    let mut e = vec![0.0; n];
    let mut work = vec![0.0; m];
    let nct = (m - 1).min(n);
    let nrt = n.saturating_sub(2);

    for k in 0..nct {
        s[k] = reflector(&mut ut[k][k..]);
        if s[k] != 0.0 {
            apply(&mut ut, k, k);
        }
        let first = k + 1;
        for j in first..n {
            e[j] = ut[j][k];
        }
        if k < nrt {
            e[k] = reflector(&mut e[first..]);
            if e[k] != 0.0 {
                let w = &mut work[first..];
                w.fill(0.0);
                for j in first..n {
                    axpy(w, e[j], &ut[j][first..]);
                }
                for j in first..n {
                    axpy(&mut ut[j][first..], -(e[j] / e[first]), w);
                }
            }
            vt[k][first..].copy_from_slice(&e[first..]);
        }
    }
    if nct < n {
        s[nct] = ut[nct][nct];
    }
    if nrt + 1 < n {
        e[nrt] = ut[n - 1][nrt];
    }
    e[n - 1] = 0.0;

    for k in (0..n).rev() {
        if k < nct && s[k] != 0.0 {
            apply(&mut ut, k, k);
            let col = &mut ut[k];
            col[..k].fill(0.0);
            col[k] = 1.0 - col[k];
            for x in &mut col[k + 1..] {
                *x = -*x;
            }
        } else {
            ut[k].fill(0.0);
            ut[k][k] = 1.0;
        }
    }
    for k in (0..n).rev() {
        if k < nrt && e[k] != 0.0 {
            apply(&mut vt, k, k + 1);
        }
        vt[k].fill(0.0);
        vt[k][k] = 1.0;
    }
    Bidiagonal { s, e, ut, vt }
}
