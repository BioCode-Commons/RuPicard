// Adapted in Rust from Apache Commons Math 3.5, SingularValueDecomposition.java.
// See LICENSE.txt and NOTICE.txt.
//! Compact SVD for the Commons Math 3.5 kernel approximation used in GATK.
#![allow(non_snake_case)]
use crate::special::fast_hypot_35 as hypot;

pub struct SingularValueDecomposition {
    singularValues: Vec<f64>,
    cachedU: Vec<Vec<f64>>,
    cachedV: Vec<Vec<f64>>,
}

const EPS: f64 = f64::EPSILON;
const TINY: f64 = f64::from_bits((1023_u64 - 966) << 52);

fn rotate(matrix: &mut [Vec<f64>], j: usize, k: usize, cs: f64, sn: f64) {
    for row in matrix {
        let t = cs * row[j] + sn * row[k];
        row[k] = -sn * row[j] + cs * row[k];
        row[j] = t;
    }
}

impl SingularValueDecomposition {
    /// Take ownership of Array2DRowRealMatrix.getData()'s private working copy.
    pub fn new(mut a: Vec<Vec<f64>>) -> Result<Self, &'static str> {
        let rows = a.len();
        let columns = a.first().map_or(0, Vec::len);
        if rows == 0 || columns == 0 {
            return Err("Matrix must have at least one row and one column.");
        }
        if a.iter().any(|r| r.len() != columns) {
            return Err("Inconsistent matrix row dimensions.");
        }
        let transposed = rows < columns;
        if transposed {
            a = (0..columns)
                .map(|j| a.iter().map(|r| r[j]).collect())
                .collect();
        }
        let (m, n) = (a.len(), a[0].len());
        let mut s = vec![0.; n];
        let mut u = vec![vec![0.; n]; m];
        let mut v = vec![vec![0.; n]; n];
        let mut e = vec![0.; n];
        let mut work = vec![0.; m];
        let nct = (m - 1).min(n);
        let nrt = n.saturating_sub(2);

        // Bidiagonal reduction. Accumulate each norm one entry at a time.
        for k in 0..nct.max(nrt) {
            if k < nct {
                s[k] = 0.;
                for row in &a[k..] {
                    s[k] = hypot(s[k], row[k]);
                }
                if s[k] != 0. {
                    if a[k][k] < 0. {
                        s[k] = -s[k];
                    }
                    for row in &mut a[k..] {
                        row[k] /= s[k];
                    }
                    a[k][k] += 1.;
                }
                s[k] = -s[k];
            }
            for j in k + 1..n {
                if k < nct && s[k] != 0. {
                    let mut t = 0.;
                    for row in &a[k..] {
                        t += row[k] * row[j];
                    }
                    t = -t / a[k][k];
                    for row in &mut a[k..] {
                        row[j] += t * row[k];
                    }
                }
                e[j] = a[k][j];
            }
            if k < nct {
                for i in k..m {
                    u[i][k] = a[i][k];
                }
            }
            if k < nrt {
                e[k] = 0.;
                for i in k + 1..n {
                    e[k] = hypot(e[k], e[i]);
                }
                if e[k] != 0. {
                    if e[k + 1] < 0. {
                        e[k] = -e[k];
                    }
                    let divisor = e[k];
                    for entry in &mut e[k + 1..] {
                        *entry /= divisor;
                    }
                    e[k + 1] += 1.;
                }
                e[k] = -e[k];
                if k + 1 < m && e[k] != 0. {
                    work[k + 1..].fill(0.);
                    for j in k + 1..n {
                        for i in k + 1..m {
                            work[i] += e[j] * a[i][j];
                        }
                    }
                    for j in k + 1..n {
                        let t = -e[j] / e[k + 1];
                        for i in k + 1..m {
                            a[i][j] += t * work[i];
                        }
                    }
                }
                for i in k + 1..n {
                    v[i][k] = e[i];
                }
            }
        }
        let mut p = n;
        if nct < n {
            s[nct] = a[nct][nct];
        }
        if nrt + 1 < p {
            e[nrt] = a[nrt][p - 1];
        }
        e[p - 1] = 0.;

        for (j, row) in u.iter_mut().enumerate().take(n).skip(nct) {
            row[j] = 1.;
        }
        for k in (0..nct).rev() {
            if s[k] != 0. {
                for j in k + 1..n {
                    let mut t = 0.;
                    for row in &u[k..] {
                        t += row[k] * row[j];
                    }
                    t = -t / u[k][k];
                    for row in &mut u[k..] {
                        row[j] += t * row[k];
                    }
                }
                for row in &mut u[k..] {
                    row[k] = -row[k];
                }
                u[k][k] += 1.;
                for row in &mut u[..k.saturating_sub(1)] {
                    row[k] = 0.;
                }
            } else {
                for row in &mut u {
                    row[k] = 0.;
                }
                u[k][k] = 1.;
            }
        }
        for k in (0..n).rev() {
            if k < nrt && e[k] != 0. {
                for j in k + 1..n {
                    let mut t = 0.;
                    for row in &v[k + 1..] {
                        t += row[k] * row[j];
                    }
                    t = -t / v[k + 1][k];
                    for row in &mut v[k + 1..] {
                        row[j] += t * row[k];
                    }
                }
            }
            for row in &mut v {
                row[k] = 0.;
            }
            v[k][k] = 1.;
        }

        let pp = p - 1;
        while p > 0 {
            // k is already one past the negligible superdiagonal element.
            let mut k = p - 1;
            while k > 0 {
                let threshold = TINY + EPS * (s[k - 1].abs() + s[k].abs());
                // Deliberately terminate on NaN as in MATH-947.
                if e[k - 1].abs().partial_cmp(&threshold) != Some(std::cmp::Ordering::Greater) {
                    e[k - 1] = 0.;
                    break;
                }
                k -= 1;
            }
            let kase = if k == p - 1 {
                4
            } else {
                let mut ks = p;
                while ks > k {
                    let j = ks - 1;
                    let t = e[j].abs() + if j != k { e[j - 1].abs() } else { 0. };
                    if s[j].abs() <= TINY + EPS * t {
                        s[j] = 0.;
                        break;
                    }
                    ks -= 1;
                }
                if ks == k {
                    3
                } else if ks == p {
                    1
                } else {
                    k = ks;
                    2
                }
            };
            match kase {
                1 => {
                    let mut f = e[p - 2];
                    e[p - 2] = 0.;
                    for j in (k..p - 1).rev() {
                        let t = hypot(s[j], f);
                        let (cs, sn) = (s[j] / t, f / t);
                        s[j] = t;
                        if j != k {
                            f = -sn * e[j - 1];
                            e[j - 1] *= cs;
                        }
                        rotate(&mut v, j, p - 1, cs, sn);
                    }
                }
                2 => {
                    let mut f = e[k - 1];
                    e[k - 1] = 0.;
                    for j in k..p {
                        let t = hypot(s[j], f);
                        let (cs, sn) = (s[j] / t, f / t);
                        s[j] = t;
                        f = -sn * e[j];
                        e[j] *= cs;
                        rotate(&mut u, j, k - 1, cs, sn);
                    }
                }
                3 => {
                    let scale = s[p - 1]
                        .abs()
                        .max(s[p - 2].abs())
                        .max(e[p - 2].abs())
                        .max(s[k].abs())
                        .max(e[k].abs());
                    let sp = s[p - 1] / scale;
                    let spm1 = s[p - 2] / scale;
                    let epm1 = e[p - 2] / scale;
                    let sk = s[k] / scale;
                    let ek = e[k] / scale;
                    let b = ((spm1 + sp) * (spm1 - sp) + epm1 * epm1) / 2.;
                    let c = (sp * epm1) * (sp * epm1);
                    let mut shift = 0.;
                    if b != 0. || c != 0. {
                        shift = (b * b + c).sqrt();
                        if b < 0. {
                            shift = -shift;
                        }
                        shift = c / (b + shift);
                    }
                    let mut f = (sk + sp) * (sk - sp) + shift;
                    let mut g = sk * ek;
                    for j in k..p - 1 {
                        let t = hypot(f, g);
                        let (cs, sn) = (f / t, g / t);
                        if j != k {
                            e[j - 1] = t;
                        }
                        f = cs * s[j] + sn * e[j];
                        e[j] = cs * e[j] - sn * s[j];
                        g = sn * s[j + 1];
                        s[j + 1] *= cs;
                        rotate(&mut v, j, j + 1, cs, sn);
                        let t = hypot(f, g);
                        let (cs, sn) = (f / t, g / t);
                        s[j] = t;
                        f = cs * e[j] + sn * s[j + 1];
                        s[j + 1] = -sn * e[j] + cs * s[j + 1];
                        g = sn * e[j + 1];
                        e[j + 1] *= cs;
                        if j < m - 1 {
                            rotate(&mut u, j, j + 1, cs, sn);
                        }
                    }
                    e[p - 2] = f;
                }
                _ => {
                    if s[k] <= 0. {
                        s[k] = if s[k] < 0. { -s[k] } else { 0. };
                        for row in &mut v {
                            row[k] = -row[k];
                        }
                    }
                    while k < pp {
                        if s[k] >= s[k + 1] {
                            break;
                        }
                        s.swap(k, k + 1);
                        for row in &mut v {
                            row.swap(k, k + 1);
                        }
                        for row in &mut u {
                            row.swap(k, k + 1);
                        }
                        k += 1;
                    }
                    p -= 1;
                }
            }
        }
        if transposed {
            std::mem::swap(&mut u, &mut v);
        }
        Ok(Self {
            singularValues: s,
            cachedU: u,
            cachedV: v,
        })
    }

    pub fn getSingularValues(&self) -> &[f64] {
        &self.singularValues
    }
    pub fn getU(&self) -> &[Vec<f64>] {
        &self.cachedU
    }
    pub fn getV(&self) -> &[Vec<f64>] {
        &self.cachedV
    }

    /// Commons Math solves by scaling the rows of U^T before multiplication.
    /// Retain that evaluation order even for very small singular values.
    pub fn getSolver(&self) -> Solver {
        let m = self.cachedU.len();
        let n = self.cachedV.len();
        let rank_bound = self.singularValues.len();
        let tol = (m.max(n) as f64 * self.singularValues[0] * EPS).max(f64::MIN_POSITIVE.sqrt());
        let mut scaled = vec![vec![0.0; m]; rank_bound];
        for (k, (&s, row)) in self.singularValues.iter().zip(&mut scaled).enumerate() {
            let inverse = if s > tol { 1.0 / s } else { 0.0 };
            for (element, u) in row.iter_mut().zip(&self.cachedU) {
                *element = u[k] * inverse;
            }
        }
        // MatrixUtils.createRealMatrix uses BlockRealMatrix above 4096
        // entries. Its generic multiply groups inner products in blocks
        // of 52 when the right operand is an Array2DRowRealMatrix.
        let blocked = n * rank_bound > 4096;
        let mut pseudo_inverse = vec![vec![0.0; m]; n];
        let mut partial = if blocked { vec![0.0; m] } else { Vec::new() };
        for (v, output) in self.cachedV.iter().zip(&mut pseudo_inverse) {
            if blocked {
                for (columns, rows) in v.chunks(52).zip(scaled.chunks(52)) {
                    partial.fill(0.0);
                    accumulate(&mut partial, columns, rows);
                    for (sum, &part) in output.iter_mut().zip(&partial) {
                        *sum += part;
                    }
                }
            } else {
                accumulate(output, v, &scaled);
            }
        }
        Solver { pseudo_inverse }
    }

    /// Move the compact factors to the caller without a second matrix copy.
    pub fn into_factors(self) -> SvdFactors {
        (self.cachedU, self.singularValues, self.cachedV)
    }
}

fn accumulate(output: &mut [f64], v: &[f64], rows: &[Vec<f64>]) {
    for (&factor, row) in v.iter().zip(rows) {
        for (sum, &entry) in output.iter_mut().zip(row) {
            *sum += factor * entry;
        }
    }
}

pub type SvdFactors = (Vec<Vec<f64>>, Vec<f64>, Vec<Vec<f64>>);

pub struct Solver {
    pseudo_inverse: Vec<Vec<f64>>,
}

impl Solver {
    pub fn getInverse(self) -> Vec<Vec<f64>> {
        self.pseudo_inverse
    }
}

/// Square dense Matrix operations as evaluated by JAMA 1.0.3.
/// This subset deliberately uses JAMA's column and pivot order, distinct
/// from the Commons Math SVD above. Each row has the same fixed length.
#[derive(Clone)]
pub struct JamaMatrix(Vec<Vec<f64>>);

impl std::ops::Index<usize> for JamaMatrix {
    type Output = [f64];
    fn index(&self, row: usize) -> &[f64] {
        &self.0[row]
    }
}

impl std::ops::IndexMut<usize> for JamaMatrix {
    fn index_mut(&mut self, row: usize) -> &mut [f64] {
        &mut self.0[row]
    }
}

impl JamaMatrix {
    pub fn new(n: usize) -> Self {
        Self(vec![vec![0.0; n]; n])
    }

    pub fn fill(&mut self, value: f64) {
        for row in &mut self.0 {
            row.fill(value);
        }
    }

    pub fn timesEquals(&mut self, value: f64) {
        for row in &mut self.0 {
            for x in row {
                *x *= value;
            }
        }
    }

    /// Matrix.times(this.transpose()) without materializing the transpose.
    pub fn timesTranspose(&self) -> Self {
        let n = self.0.len();
        let mut product = Self::new(n);
        for j in 0..n {
            for i in 0..n {
                let mut dot = 0.0;
                for k in 0..n {
                    dot += self[i][k] * self[j][k];
                }
                product[i][j] = dot;
            }
        }
        product
    }

    /// JAMA LUDecomposition, left-looking Crout/Doolittle. Reuse the
    /// factorization for det() and inverse() of an unchanged covariance.
    pub fn lu(&self) -> JamaLUDecomposition {
        let mut lu = self.clone();
        let n = lu.0.len();
        let mut piv: Vec<_> = (0..n).collect();
        let mut sign = 1.0;
        let mut col = vec![0.0; n];
        for j in 0..n {
            for i in 0..n {
                col[i] = lu[i][j];
            }
            for i in 0..n {
                let mut s = 0.0;
                for k in 0..i.min(j) {
                    s += lu[i][k] * col[k];
                }
                col[i] -= s;
                lu[i][j] = col[i];
            }
            let mut p = j;
            for i in j + 1..n {
                if col[i].abs() > col[p].abs() {
                    p = i;
                }
            }
            if p != j {
                lu.0.swap(p, j);
                piv.swap(p, j);
                sign = -sign;
            }
            let pivot = lu[j][j];
            if pivot != 0.0 {
                for i in j + 1..n {
                    lu[i][j] /= pivot;
                }
            }
        }
        JamaLUDecomposition { lu, piv, sign }
    }
}

pub struct JamaLUDecomposition {
    lu: JamaMatrix,
    piv: Vec<usize>,
    sign: f64,
}

impl JamaLUDecomposition {
    pub fn det(&self) -> f64 {
        let mut d = self.sign;
        for j in 0..self.piv.len() {
            d *= self.lu[j][j];
        }
        d
    }

    /// Solve against the identity. None is JAMA's singular-matrix error.
    pub fn inverse(&self) -> Option<JamaMatrix> {
        let n = self.piv.len();
        if (0..n).any(|j| self.lu[j][j] == 0.0) {
            return None;
        }
        let mut x = JamaMatrix::new(n);
        for (i, &p) in self.piv.iter().enumerate() {
            x[i][p] = 1.0;
        }
        for k in 0..n {
            for i in k + 1..n {
                for j in 0..n {
                    let z = x[k][j] * self.lu[i][k];
                    x[i][j] -= z;
                }
            }
        }
        for k in (0..n).rev() {
            for value in x[k].iter_mut().take(n) {
                *value /= self.lu[k][k];
            }
            for i in 0..k {
                for j in 0..n {
                    let z = x[k][j] * self.lu[i][k];
                    x[i][j] -= z;
                }
            }
        }
        Some(x)
    }
}
