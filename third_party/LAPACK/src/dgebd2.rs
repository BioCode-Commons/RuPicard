//! DGEBD2, DLARFG, DLARF1F, DORM2R and BLAS DNRM2, Reference-LAPACK/lapack 6ec7f2bc4ecf. See LICENSE.txt.
//! Householder reduction of the square Gram matrix and recovery of U.
use crate::{dgesdd::EPS, dlapy2::dlapy2};

pub(super) fn dnrm2(x: &[f64]) -> f64 {
    // IEEE binary64 constants from the three-accumulator BLAS DNRM2.
    const fn power(e: i32) -> f64 {
        f64::from_bits(((1023 + e) as u64) << 52)
    }
    let mut big = 0.0;
    let mut medium = 0.0;
    let mut small = 0.0;
    for a in x.iter().map(|v| v.abs()) {
        if a > power(486) {
            let v = a * power(-538);
            big += v * v;
        } else if a < power(-511) {
            if big == 0.0 {
                let v = a * power(537);
                small += v * v;
            }
        } else {
            medium += a * a;
        }
    }
    if big > 0.0 {
        return power(538) * (big + (medium * power(-538)) * power(-538)).sqrt();
    }
    if small == 0.0 {
        return medium.sqrt();
    }
    let a = small.sqrt() / power(537);
    if medium == 0.0 {
        return a;
    }
    let b = medium.sqrt();
    let hi = a.max(b);
    let ratio = a.min(b) / hi;
    (hi * hi * (1.0 + ratio * ratio)).sqrt()
}

fn dlarfg(v: &mut [f64]) -> f64 {
    let (head, tail) = v.split_first_mut().unwrap();
    let norm = dnrm2(tail);
    if norm == 0.0 {
        return 0.0;
    }
    let floor = f64::MIN_POSITIVE / EPS;
    let mut beta = -dlapy2(*head, norm).copysign(*head);
    let mut count = 0;
    while beta.abs() < floor && count < 20 {
        let scale = 1.0 / floor;
        for t in &mut *tail {
            *t *= scale;
        }
        *head *= scale;
        beta *= scale;
        count += 1;
    }
    if count > 0 {
        beta = -dlapy2(*head, dnrm2(tail)).copysign(*head);
    }
    let tau = (beta - *head) / beta;
    let factor = 1.0 / (*head - beta);
    for t in tail {
        *t *= factor;
    }
    for _ in 0..count {
        beta *= floor;
    }
    *head = beta;
    tau
}

// DLARF1F uses an implicit leading one. Its tail product is accumulated
// before the leading element. DGER scales the right operand first.
fn dlarf1f_left(v: &[f64], tau: f64, col: &mut [f64]) {
    if tau == 0.0 {
        return;
    }
    let last = v.iter().rposition(|&t| t != 0.0).unwrap_or(0);
    if last == 0 {
        col[0] *= 1.0 - tau;
        return;
    }
    let mut w = 0.0;
    for i in 1..=last {
        w += col[i] * v[i];
    }
    w += col[0];
    let tmp = -tau * w;
    col[0] += tmp;
    if w != 0.0 {
        for i in 1..=last {
            col[i] += v[i] * tmp;
        }
    }
}

fn dlarf1f_right(n: usize, a: &mut [f64], first: usize, v: &[f64], tau: f64) {
    if tau == 0.0 {
        return;
    }
    let last = v.iter().rposition(|&t| t != 0.0).unwrap_or(0);
    for i in first..n {
        let base = first * n + i;
        if last == 0 {
            a[base] *= 1.0 - tau;
            continue;
        }
        let mut w = 0.0;
        for j in 1..=last {
            w += a[base + j * n] * v[j];
        }
        w += a[base];
        a[base] += -tau * w;
        for j in 1..=last {
            if v[j] != 0.0 {
                a[base + j * n] += w * (-tau * v[j]);
            }
        }
    }
}

pub(super) fn dgebd2(n: usize, a: &mut [f64]) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let mut d = vec![0.0; n];
    let mut e = vec![0.0; n - 1];
    let mut tau = vec![0.0; n];
    let mut right = Vec::with_capacity(n - 1);
    for i in 0..n {
        let (done, tail) = a.split_at_mut((i + 1) * n);
        let left = &mut done[i * n + i..];
        tau[i] = dlarfg(left);
        d[i] = left[0];
        if i + 1 == n {
            break;
        }
        for col in tail.chunks_exact_mut(n) {
            dlarf1f_left(left, tau[i], &mut col[i..]);
        }
        right.clear();
        right.extend(tail.chunks_exact(n).map(|col| col[i]));
        let tau_p = dlarfg(&mut right);
        e[i] = right[0];
        for (col, &x) in tail.chunks_exact_mut(n).zip(&right) {
            col[i] = x;
        }
        dlarf1f_right(n, a, i + 1, &right, tau_p);
    }
    (d, e, tau)
}

pub(super) fn dorm2r(n: usize, a: &[f64], tau: &[f64], u: &mut [f64]) {
    for i in (0..n).rev() {
        let left = &a[i * n + i..(i + 1) * n];
        for col in u.chunks_exact_mut(n) {
            dlarf1f_left(left, tau[i], &mut col[i..]);
        }
    }
}
