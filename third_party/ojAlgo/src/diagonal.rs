//! Shared diagonalisation for the raw and primitive implementations.
//! Derived from ojAlgo 44.0.0 SingularValueDecomposition. See ../LICENSE.txt.
use crate::Bidiagonal;

const TINY: f64 = f64::from_bits((1023 - 966) << 52);

/// PrimitiveFunction.HYPOT rounds the ratio before taking the square root.
pub(crate) fn hypot(a: f64, b: f64) -> f64 {
    let (a, b) = (a.abs(), b.abs());
    if a > b {
        let r = b / a;
        a * (1.0 + r * r).sqrt()
    } else if b > 0.0 {
        let r = a / b;
        b * (1.0 + r * r).sqrt()
    } else {
        0.0
    }
}

fn rotateRight<const RAW: bool>(
    columns: &mut [Vec<f64>],
    low: usize,
    high: usize,
    cos: f64,
    sin: f64,
) {
    let [a, b] = columns
        .get_disjoint_mut([low, high])
        .expect("distinct rotation axes");
    for (x, y) in a.iter_mut().zip(b) {
        let (u, v) = (*x, *y);
        *x = if RAW {
            -sin * v + cos * u
        } else {
            cos * u - sin * v
        };
        *y = cos * v + sin * u;
    }
}

impl Bidiagonal {
    fn doCase1<const RAW: bool>(&mut self, p: usize, k: usize) {
        let Self { s, e, vt, .. } = self;
        let mut f = std::mem::take(&mut e[p - 2]);
        for j in (k..p - 1).rev() {
            let norm = hypot(s[j], f);
            let (cos, sin) = (s[j] / norm, f / norm);
            s[j] = norm;
            rotateRight::<RAW>(vt, p - 1, j, cos, sin);
            if j > k {
                f = -sin * e[j - 1];
                e[j - 1] *= cos;
            }
        }
    }

    fn doCase2<const RAW: bool>(&mut self, p: usize, k: usize) {
        let Self { s, e, ut, .. } = self;
        let mut f = std::mem::take(&mut e[k - 1]);
        for j in k..p {
            let norm = hypot(s[j], f);
            let (cos, sin) = (s[j] / norm, f / norm);
            s[j] = norm;
            rotateRight::<RAW>(ut, k - 1, j, cos, sin);
            f = -sin * e[j];
            e[j] *= cos;
        }
    }

    fn doCase3<const RAW: bool>(&mut self, p: usize, k: usize) {
        let Self { s, e, ut, vt } = self;
        let scale = s[p - 1]
            .abs()
            .max(s[p - 2].abs())
            .max(e[p - 2].abs())
            .max(s[k].abs())
            .max(e[k].abs());
        let (sp1, sp2, ep2) = (s[p - 1] / scale, s[p - 2] / scale, e[p - 2] / scale);
        let (sk, ek) = (s[k] / scale, e[k] / scale);
        let b = ((sp2 + sp1) * (sp2 - sp1) + ep2 * ep2) / 2.0;
        let c = (sp1 * ep2) * (sp1 * ep2);
        let mut shift = 0.0;
        if b != 0.0 || c != 0.0 {
            shift = (b * b + c).sqrt();
            if b < 0.0 {
                shift = -shift;
            }
            shift = c / (b + shift);
        }
        let mut f = (sk + sp1) * (sk - sp1) + shift;
        let mut g = sk * ek;
        for j in k..p - 1 {
            let norm = hypot(f, g);
            let (cos, sin) = (f / norm, g / norm);
            if j != k {
                e[j - 1] = norm;
            }
            f = cos * s[j] + sin * e[j];
            e[j] = cos * e[j] - sin * s[j];
            g = sin * s[j + 1];
            s[j + 1] *= cos;
            rotateRight::<RAW>(vt, j + 1, j, cos, sin);
            let norm = hypot(f, g);
            let (cos, sin) = (f / norm, g / norm);
            s[j] = norm;
            f = cos * e[j] + sin * s[j + 1];
            s[j + 1] = -sin * e[j] + cos * s[j + 1];
            g = sin * e[j + 1];
            e[j + 1] *= cos;
            rotateRight::<RAW>(ut, j + 1, j, cos, sin);
        }
        e[p - 2] = f;
    }

    fn doCase4(&mut self, mut k: usize) {
        if self.s[k] <= 0.0 {
            self.s[k] = self.s[k].abs();
            for x in &mut self.vt[k] {
                *x = -*x;
            }
        }
        while k + 1 < self.s.len() && self.s[k] < self.s[k + 1] {
            self.s.swap(k, k + 1);
            self.ut.swap(k, k + 1);
            self.vt.swap(k, k + 1);
            k += 1;
        }
    }

    pub(crate) fn toDiagonal<const RAW: bool>(&mut self) -> Result<(), &'static str> {
        let mut p = self.s.len();
        while p != 0 {
            // start is k + 1 in the upstream search, avoiding a -1 sentinel.
            let mut start = p - 1;
            while start > 0 {
                let i = start - 1;
                let t = self.s[i].abs() + self.s[start].abs();
                if !t.is_finite() || !self.e[i].is_finite() {
                    return Err("Non-finite bidiagonal during SVD");
                }
                if self.e[i].abs() <= TINY + f64::EPSILON * t {
                    self.e[i] = 0.0;
                    break;
                }
                start -= 1;
            }
            if start == p - 1 {
                self.doCase4(start);
                p -= 1;
                continue;
            }
            let negligible = (start..p).rev().find(|&i| {
                let t = self.e[i].abs() + if i == start { 0.0 } else { self.e[i - 1].abs() };
                self.s[i].abs() <= TINY + f64::EPSILON * t
            });
            if let Some(i) = negligible {
                self.s[i] = 0.0;
                if i == p - 1 {
                    self.doCase1::<RAW>(p, start);
                } else {
                    self.doCase2::<RAW>(p, i + 1);
                }
            } else {
                self.doCase3::<RAW>(p, start);
            }
        }
        Ok(())
    }
}
