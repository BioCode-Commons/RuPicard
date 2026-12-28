//! Upper bidiagonal QR iteration with left vectors only.
//! DLASDQ and DBDSDC both reorder columns, including tied singular values.
use crate::{dgesdd::EPS, rotations::{dlas2, dlasv2, dlartg}};

fn rotate(u: &mut [f64], n: usize, j: usize, c: f64, s: f64) {
    if c == 1.0 && s == 0.0 { return; }
    let (x, y) = u[j * n..(j + 2) * n].split_at_mut(n);
    for (a, b) in x.iter_mut().zip(y) {
        let temp = c * *a + s * *b;
        *b = c * *b - s * *a;
        *a = temp;
    }
}

fn swap(d: &mut [f64], u: &mut [f64], j: usize, k: usize) {
    if j == k { return; }
    d.swap(j, k);
    let n = d.len();
    for i in 0..n { u.swap(j * n + i, k * n + i); }
}

fn order(d: &mut [f64], u: &mut [f64]) {
    for x in &mut *d { *x = x.abs(); }
    let n = d.len();
    for end in (1..n).rev() {
        let mut pos = 0;
        for j in 1..=end {
            if d[j] <= d[pos] { pos = j; }
        }
        swap(d, u, pos, end);
    }
    // The two selection passes may permute equal columns. Skipping them
    // for repeated values would change the chosen left singular vectors.
    if d.windows(2).any(|w| w[0] == w[1]) {
        for ascending in [true, false] {
            for start in 0..n - 1 {
                let mut pos = start;
                for j in start + 1..n {
                    if if ascending { d[j] < d[pos] } else { d[j] > d[pos] } { pos = j; }
                }
                swap(d, u, pos, start);
            }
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
        if self.forward { self.lo + offset } else { self.hi - offset }
    }

    fn edge(&self, offset: usize) -> usize {
        if self.forward { self.lo + offset } else { self.hi - 1 - offset }
    }

    fn zero_shift(&self, d: &mut [f64], e: &mut [f64], u: &mut [f64]) {
        let (mut cs, mut oldcs, mut oldsn) = (1.0, 1.0, 0.0);
        let length = self.hi - self.lo;
        for i in 0..length {
            let a = self.index(i);
            let b = self.index(i + 1);
            let edge = self.edge(i);
            let (c, s, r) = dlartg(d[a] * cs, e[edge]);
            if i != 0 { e[self.edge(i - 1)] = oldsn * r; }
            cs = c;
            (oldcs, oldsn, d[a]) = dlartg(oldcs * r, d[b] * s);
            if self.forward { rotate(u, d.len(), edge, oldcs, oldsn); }
            else { rotate(u, d.len(), edge, c, -s); }
        }
        let last = self.index(length);
        let h = d[last] * cs;
        d[last] = h * oldcs;
        e[self.edge(length - 1)] = h * oldsn;
    }

    fn shifted(&self, d: &mut [f64], e: &mut [f64], u: &mut [f64], shift: f64) {
        let first = d[self.index(0)];
        let mut f = (first.abs() - shift) * (1.0_f64.copysign(first) + shift / first);
        let mut g = e[self.edge(0)];
        let length = self.hi - self.lo;
        for i in 0..length {
            let a = self.index(i);
            let b = self.index(i + 1);
            let edge = self.edge(i);
            let (cr, sr, r) = dlartg(f, g);
            if i != 0 { e[self.edge(i - 1)] = r; }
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
            if self.forward { rotate(u, d.len(), edge, cl, sl); }
            else { rotate(u, d.len(), edge, cr, -sr); }
        }
        e[self.edge(length - 1)] = f;
    }
}

pub(super) fn dbdsqr(d: &mut [f64], e: &mut [f64], u: &mut [f64]) -> Result<(), &'static str> {
    let n = d.len();
    let size = n as f64;
    let tol = EPS.powf(-0.125).clamp(10.0, 100.0) * EPS;
    let mut mu = d[0].abs();
    let mut min = mu;
    for i in 1..n {
        if min == 0.0 { break; }
        mu = d[i].abs() * (mu / (mu + e[i - 1].abs()));
        min = min.min(mu);
    }
    let threshold = (tol * (min / size.sqrt())).max(6.0 * (size * (size * f64::MIN_POSITIVE)));
    let mut active = n;
    let mut old: Option<Window> = None;
    let mut forward = true;
    let mut steps = 0;
    'outer: while active > 1 {
        if steps > 6 * n * n { return Err("DBDSQR did not converge."); }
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
            let (large, small, cl, sl) = dlasv2(d[lo], e[lo], d[hi]);
            d[lo] = large;
            d[hi] = small;
            e[lo] = 0.0;
            rotate(u, n, lo, cl, sl);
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
            if first > 0.0 && (shift / first).powi(2) < EPS { shift = 0.0; }
        }
        steps += hi - lo;
        if shift == 0.0 { w.zero_shift(d, e, u); }
        else { w.shifted(d, e, u, shift); }
        if e[last].abs() <= threshold { e[last] = 0.0; }
        old = Some(w);
    }
    order(d, u);
    Ok(())
}
