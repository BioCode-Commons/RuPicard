//! DBDSQR, Reference-LAPACK/lapack 6ec7f2bc4ecf. See LICENSE.txt.
//! Upper bidiagonal QR iteration with left and optional right vectors.
//! DLASDQ and DBDSDC both reorder columns, including tied singular values.
use crate::{
    dgesdd::EPS,
    rotations::{dlartg, dlas2, dlasv2, drot},
};

/// Views of the diagonal blocks in the full column-major U and VT.
/// The active QR window always has at most n columns, but VT can have
/// n + 1 columns for a rectangular leaf, or zero on the left-only path.
pub(super) struct Vectors<'a> {
    pub n: usize,
    pub m: usize,
    pub u: &'a mut [f64],
    pub ldu: usize,
    pub vt: &'a mut [f64],
    pub ldvt: usize,
}

// DLASR uses the second element as its temporary. The terminal 2-by-2
// DROT instead saves the new first element, even for an identity rotation.
#[inline]
fn pair<const DROT: bool>(x: &mut f64, y: &mut f64, c: f64, s: f64) {
    if DROT {
        let (t, next) = drot(*x, *y, c, s);
        *y = next;
        *x = t;
    } else {
        let t = *y;
        *y = c * t - s * *x;
        *x = s * t + c * *x;
    }
}

impl Vectors<'_> {
    pub(super) fn columns<const DROT: bool>(&mut self, j: usize, c: f64, s: f64) {
        if !DROT && c == 1.0 && s == 0.0 {
            return;
        }
        let (x, y) = self.u[j * self.ldu..].split_at_mut(self.ldu);
        let cols = x[..self.n].iter_mut().zip(&mut y[..self.n]);
        if self.m == 0 {
            // Keep the arithmetic of the original left-only driver.
            for (a, b) in cols {
                pair::<true>(a, b, c, s);
            }
        } else {
            for (a, b) in cols {
                pair::<DROT>(a, b, c, s);
            }
        }
    }

    pub(super) fn rows<const DROT: bool>(&mut self, j: usize, c: f64, s: f64) {
        if self.m == 0 || (!DROT && c == 1.0 && s == 0.0) {
            return;
        }
        for col in self.vt.chunks_mut(self.ldvt).take(self.m) {
            let (x, y) = col.split_at_mut(j + 1);
            pair::<DROT>(&mut x[j], &mut y[0], c, s);
        }
    }

    fn swap(&mut self, d: &mut [f64], j: usize, k: usize) {
        if j == k {
            return;
        }
        d.swap(j, k);
        for col in self.vt.chunks_mut(self.ldvt).take(self.m) {
            col.swap(j, k);
        }
        for i in 0..self.n {
            self.u.swap(j * self.ldu + i, k * self.ldu + i);
        }
    }

    /// DBDSQR moves each last minimum to the end of its unsorted prefix.
    fn order(&mut self, d: &mut [f64]) {
        for (i, x) in d.iter_mut().enumerate() {
            if *x == 0.0 {
                *x = 0.0;
            } else if *x < 0.0 {
                *x = -*x;
                for col in self.vt.chunks_mut(self.ldvt).take(self.m) {
                    col[i] = -col[i];
                }
            }
        }
        for end in (1..self.n).rev() {
            let mut pos = 0;
            for j in 1..=end {
                if d[j] <= d[pos] {
                    pos = j;
                }
            }
            self.swap(d, pos, end);
        }
    }

    /// DLASDQ and DBDSDC choose the first minimum/maximum in the suffix.
    pub(super) fn select(&mut self, d: &mut [f64], ascending: bool) {
        for start in 0..self.n {
            let mut pos = start;
            for j in start + 1..self.n {
                if if ascending {
                    d[j] < d[pos]
                } else {
                    d[j] > d[pos]
                } {
                    pos = j;
                }
            }
            self.swap(d, pos, start);
        }
    }
}

struct Window {
    lo: usize,
    hi: usize,
    forward: bool,
}

impl Window {
    fn index(&self, offset: usize) -> usize {
        if self.forward {
            self.lo + offset
        } else {
            self.hi - offset
        }
    }

    fn edge(&self, offset: usize) -> usize {
        if self.forward {
            self.lo + offset
        } else {
            self.hi - 1 - offset
        }
    }

    // Each sweep applies independent rotations to VT and U. Apply each
    // pair immediately in DLASR's traversal order, without a work array.
    fn apply(&self, v: &mut Vectors<'_>, j: usize, cr: f64, sr: f64, cl: f64, sl: f64) {
        if self.forward {
            v.rows::<false>(j, cr, sr);
            v.columns::<false>(j, cl, sl);
        } else {
            v.rows::<false>(j, cl, -sl);
            v.columns::<false>(j, cr, -sr);
        }
    }

    fn zero_shift(&self, d: &mut [f64], e: &mut [f64], v: &mut Vectors<'_>) {
        let (mut cs, mut oldcs, mut oldsn) = (1.0, 1.0, 0.0);
        let length = self.hi - self.lo;
        for i in 0..length {
            let a = self.index(i);
            let b = self.index(i + 1);
            let edge = self.edge(i);
            let (c, s, r) = dlartg(d[a] * cs, e[edge]);
            if i != 0 {
                e[self.edge(i - 1)] = oldsn * r;
            }
            cs = c;
            (oldcs, oldsn, d[a]) = dlartg(oldcs * r, d[b] * s);
            self.apply(v, edge, c, s, oldcs, oldsn);
        }
        let last = self.index(length);
        let h = d[last] * cs;
        d[last] = h * oldcs;
        e[self.edge(length - 1)] = h * oldsn;
    }

    fn shifted(&self, d: &mut [f64], e: &mut [f64], v: &mut Vectors<'_>, shift: f64) {
        let first = d[self.index(0)];
        let mut f = (first.abs() - shift) * (1.0_f64.copysign(first) + shift / first);
        let mut g = e[self.edge(0)];
        let length = self.hi - self.lo;
        for i in 0..length {
            let a = self.index(i);
            let b = self.index(i + 1);
            let edge = self.edge(i);
            let (cr, sr, r) = dlartg(f, g);
            if i != 0 {
                e[self.edge(i - 1)] = r;
            }
            f = cr * d[a] + sr * e[edge];
            e[edge] = cr * e[edge] - sr * d[a];
            g = sr * d[b];
            d[b] *= cr;
            let (cl, sl, r) = dlartg(f, g);
            d[a] = r;
            f = cl * e[edge] + sl * d[b];
            d[b] = cl * d[b] - sl * e[edge];
            if i + 1 < length {
                let next = self.edge(i + 1);
                g = sl * e[next];
                e[next] *= cl;
            }
            self.apply(v, edge, cr, sr, cl, sl);
        }
        e[self.edge(length - 1)] = f;
    }
}

pub(super) fn dbdsqr(d: &mut [f64], e: &mut [f64], u: &mut [f64]) -> Result<(), &'static str> {
    let n = d.len();
    let mut v = Vectors {
        n,
        m: 0,
        u,
        ldu: n,
        vt: &mut [],
        ldvt: 1,
    };
    if upper(d, e, &mut v) != 0 {
        return Err("DBDSQR did not converge.");
    }
    // The two selection passes may permute equal columns. Skipping them
    // for repeated values would change the chosen left singular vectors.
    if d.windows(2).any(|w| w[0] == w[1]) {
        v.select(d, true);
        v.select(d, false);
    }
    Ok(())
}

pub(super) fn upper(d: &mut [f64], e: &mut [f64], v: &mut Vectors<'_>) -> i32 {
    let n = d.len();
    if n <= 1 {
        v.order(d);
        return 0;
    }
    let size = n as f64;
    let tol = EPS.powf(-0.125).clamp(10.0, 100.0) * EPS;
    let mut mu = d[0].abs();
    let mut min = mu;
    for i in 1..n {
        if min == 0.0 {
            break;
        }
        mu = d[i].abs() * (mu / (mu + e[i - 1].abs()));
        min = min.min(mu);
    }
    let threshold = (tol * (min / size.sqrt())).max(6.0 * (size * (size * f64::MIN_POSITIVE)));
    let mut active = n;
    let mut old: Option<Window> = None;
    let mut forward = true;
    let mut steps = 0;
    'outer: while active > 1 {
        if steps > 6 * n * n {
            return e[..n - 1].iter().filter(|&&x| x != 0.0).count() as i32;
        }
        let hi = active - 1;
        let mut lo = hi;
        let mut max = d[hi].abs();
        while lo > 0 {
            if e[lo - 1].abs() <= threshold {
                e[lo - 1] = 0.0;
                break;
            }
            lo -= 1;
            max = max.max(d[lo].abs()).max(e[lo].abs());
        }
        if hi == lo {
            active -= 1;
            continue;
        }
        if hi == lo + 1 {
            let (large, small, cl, sl, cr, sr) = dlasv2(d[lo], e[lo], d[hi]);
            d[lo] = large;
            e[lo] = 0.0;
            d[hi] = small;
            v.rows::<true>(lo, cr, sr);
            if v.m == 0 {
                // Retain the left-only driver's identity shortcut.
                v.columns::<false>(lo, cl, sl);
            } else {
                v.columns::<true>(lo, cl, sl);
            }
            active -= 2;
            continue;
        }
        if old.as_ref().is_none_or(|w| lo > w.hi || hi < w.lo) {
            forward = d[lo].abs() >= d[hi].abs();
        }
        let w = Window { lo, hi, forward };
        let last = w.edge(hi - lo - 1);
        if e[last].abs() <= tol * d[w.index(hi - lo)].abs() {
            e[last] = 0.0;
            continue;
        }
        let first = d[w.index(0)].abs();
        mu = first;
        let mut min = mu;
        for i in 0..hi - lo {
            let link = &mut e[w.edge(i)];
            if link.abs() <= tol * mu {
                *link = 0.0;
                continue 'outer;
            }
            mu = d[w.index(i + 1)].abs() * (mu / (mu + link.abs()));
            min = min.min(mu);
        }
        let mut shift = 0.0;
        if size * tol * (min / max) > EPS.max(0.01 * tol) {
            shift = dlas2(d[last], e[last], d[last + 1]);
            if first > 0.0 && (shift / first).powi(2) < EPS {
                shift = 0.0;
            }
        }
        steps += hi - lo;
        if shift == 0.0 {
            w.zero_shift(d, e, v);
        } else {
            w.shifted(d, e, v, shift);
        }
        if e[last].abs() <= threshold {
            e[last] = 0.0;
        }
        old = Some(w);
    }
    v.order(d);
    0
}
