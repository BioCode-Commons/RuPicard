// Adapted from ojAlgo 44.0.0, Copyright 1997-2017 Optimatika. See LICENSE.txt.
//! PrimitiveDenseStore bidiagonal reduction, including compact Q1 and Q2.

use crate::Bidiagonal;

// PrimitiveScalar.isSmall(ONE, x) uses NumberContext.getMath(DECIMAL64).
const SMALL: f64 = 1.0e-15;

// GenerateApplyAndCopyHouseholderColumn and Row use the same scalar order.
// The caller has copied only the active suffix, so its implicit one is at 0.
// A skipped reflector leaves the corresponding matrix entries untouched.
fn generate(vector: &mut [f64]) -> Option<(f64, f64)> {
    let mut norm_inf: f64 = 0.0;
    for &value in vector.iter() {
        let magnitude = value.abs();
        if magnitude.is_nan() || magnitude > norm_inf {
            norm_inf = magnitude;
        }
    }
    if norm_inf == 0.0 {
        return None;
    }
    let mut norm2 = 0.0;
    for x in &mut vector[1..] {
        *x /= norm_inf;
        norm2 += *x * *x;
    }
    if norm2 <= SMALL {
        return None;
    }
    let mut scale = vector[0] / norm_inf;
    norm2 = (norm2 + scale * scale).sqrt();
    let diagonal = if scale <= 0.0 {
        scale -= norm2;
        norm2 * norm_inf
    } else {
        scale += norm2;
        -norm2 * norm_inf
    };
    vector[0] = 1.0;
    for x in &mut vector[1..] {
        *x /= scale;
    }
    Some((diagonal, scale.abs() / norm2))
}

// HouseholderLeft.invoke applies one DOT and one AXPY to each column.
fn transform_left(columns: &mut [Vec<f64>], first_row: usize, vector: &[f64], beta: f64) {
    for column in columns {
        let data = &mut column[first_row..];
        let mut dot = 0.0;
        for (&x, &v) in data.iter().zip(vector) {
            dot += x * v;
        }
        let scale = -(dot * beta);
        for (x, &v) in data.iter_mut().zip(vector) {
            *x += scale * v;
        }
    }
}

// HouseholderRight.invoke scales each coefficient before its product.
// Moving beta outside this accumulation changes the last bits.
fn transform_right(
    columns: &mut [Vec<f64>],
    first_row: usize,
    vector: &[f64],
    beta: f64,
    work: &mut [f64],
) {
    work.fill(0.0);
    for (column, &v) in columns.iter().zip(vector) {
        let scale = beta * v;
        for (w, &x) in work.iter_mut().zip(&column[first_row..]) {
            *w += scale * x;
        }
    }
    for (column, &v) in columns.iter_mut().zip(vector) {
        for (x, &w) in column[first_row..].iter_mut().zip(work.iter()) {
            *x += -v * w;
        }
    }
}

// HouseholderReference.isZero examines the stored tail, even if generation
// originally skipped a tiny column. Householder.Primitive.copy then recomputes
// beta from the stored vector with its implicit leading one.
fn apply_reference(columns: &mut [Vec<f64>], first_row: usize, vector: &mut [f64]) {
    if vector[1..].iter().all(|x| x.abs() <= SMALL) {
        return;
    }
    vector[0] = 1.0;
    let mut norm2 = 0.0;
    for &x in vector.iter() {
        norm2 += x * x;
    }
    transform_left(columns, first_row, vector, 2.0 / norm2);
}

fn eye_transposed(rows: usize, columns: usize) -> Vec<Vec<f64>> {
    let mut result = vec![vec![0.0; rows]; columns];
    for (i, col) in result.iter_mut().enumerate() {
        col[i] = 1.0;
    }
    result
}

pub(crate) fn bidiagonal(input: &[Vec<f64>]) -> Bidiagonal {
    let rows = input.len();
    let cols = input.first().map_or(0, Vec::len);
    let (m, n) = (rows.max(cols), rows.min(cols));
    // SingularValueDecomposition.compute transposes wide real matrices.
    // A vector per physical column preserves the dense store's traversal.
    let mut columns = if rows < cols {
        input.to_vec()
    } else {
        (0..n)
            .map(|j| input.iter().map(|row| row[j]).collect())
            .collect()
    };
    let mut scratch = vec![0.0; m];
    let mut work = vec![0.0; m];
    for k in 0..n {
        if k + 1 < m {
            let vector = &mut scratch[k..];
            vector.copy_from_slice(&columns[k][k..]);
            if let Some((diagonal, beta)) = generate(vector) {
                columns[k][k] = diagonal;
                columns[k][k + 1..].copy_from_slice(&vector[1..]);
                transform_left(&mut columns[k + 1..], k, vector, beta);
            }
        }
        if k + 2 < n {
            let first = k + 1;
            let active = &mut columns[first..];
            let vector = &mut scratch[first..n];
            for (v, column) in vector.iter_mut().zip(active.iter()) {
                *v = column[k];
            }
            if let Some((superdiagonal, beta)) = generate(vector) {
                active[0][k] = superdiagonal;
                for (column, &v) in active[1..].iter_mut().zip(&vector[1..]) {
                    column[k] = v;
                }
                transform_right(active, first, vector, beta, &mut work[first..]);
            }
        }
    }

    let s = (0..n).map(|k| columns[k][k]).collect();
    let mut e = vec![0.0; n];
    for k in 1..n {
        e[k - 1] = columns[k][k - 1];
    }

    // BidiagonalDecomposition.makeQ1 and makeQ2 apply the stored reflectors
    // in reverse order. Q2 starts at column k but its vector starts at k + 1.
    let mut ut = eye_transposed(m, n);
    let mut vt = eye_transposed(n, n);
    for k in (0..n.min(m.saturating_sub(1))).rev() {
        apply_reference(&mut ut[k..], k, &mut columns[k][k..]);
    }
    for k in (0..n.saturating_sub(1)).rev() {
        let first = k + 1;
        let vector = &mut scratch[first..n];
        for (v, column) in vector.iter_mut().zip(&columns[first..]) {
            *v = column[k];
        }
        apply_reference(&mut vt[k..], first, vector);
    }
    Bidiagonal { s, e, ut, vt }
}
