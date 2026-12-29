//! DLARTG, DLAS2, DLASV2 and BLAS DROT, Reference-LAPACK/lapack 6ec7f2bc4ecf. See LICENSE.txt.
//! Real Givens rotations and triangular two-by-two SVD (LAPACK 3.12.1).
use crate::dgesdd::EPS;

fn sign(x: f64) -> f64 {
    1.0_f64.copysign(x)
}
fn sq(x: f64) -> f64 {
    x * x
}

/// One DROT pair. The second result uses the original first element.
#[inline]
pub(super) fn drot(x: f64, y: f64, c: f64, s: f64) -> (f64, f64) {
    (c * x + s * y, c * y - s * x)
}

pub(super) fn dlartg(f: f64, g: f64) -> (f64, f64, f64) {
    if g == 0.0 {
        return (1.0, 0.0, f);
    }
    if f == 0.0 {
        return (0.0, sign(g), g.abs());
    }
    let safmin = f64::MIN_POSITIVE;
    let safmax = 1.0 / safmin;
    let rtmin = safmin.sqrt();
    let rtmax = (safmax / 2.0).sqrt();
    let low = f.abs().min(g.abs());
    let high = f.abs().max(g.abs());
    if low > rtmin && high < rtmax {
        let d = (f * f + g * g).sqrt();
        let c = f.abs() / d;
        let r = d.copysign(f);
        return (c, g / r, r);
    }
    let u = high.clamp(safmin, safmax);
    let fs = f / u;
    let gs = g / u;
    let d = (fs * fs + gs * gs).sqrt();
    let c = fs.abs() / d;
    let r = d.copysign(f);
    (c, gs / r, r * u)
}

/// Only the smaller singular value of [f,g;0,h] enters the QR shift.
pub(super) fn dlas2(f: f64, g: f64, h: f64) -> f64 {
    let hi = f.abs().max(h.abs());
    let lo = f.abs().min(h.abs());
    if lo == 0.0 {
        return 0.0;
    }
    let sum = 1.0 + lo / hi;
    let diff = (hi - lo) / hi;
    if g.abs() < hi {
        let ratio2 = sq(g.abs() / hi);
        let c = 2.0 / ((sq(sum) + ratio2).sqrt() + (sq(diff) + ratio2).sqrt());
        lo * c
    } else {
        let ratio = hi / g.abs();
        if ratio == 0.0 {
            return (lo * hi) / g.abs();
        }
        let c = 1.0 / ((1.0 + sq(sum * ratio)).sqrt() + (1.0 + sq(diff * ratio)).sqrt());
        let small = (lo * c) * ratio;
        small + small
    }
}

/// Signed singular values (max, min), then left and right (cos, sin).
pub(super) fn dlasv2(f: f64, g: f64, h: f64) -> (f64, f64, f64, f64, f64, f64) {
    let swap = h.abs() > f.abs();
    let (ft, ht) = if swap { (h, f) } else { (f, h) };
    let (fa, ha, ga) = (ft.abs(), ht.abs(), g.abs());
    let (large, small, clt, slt, crt, srt) = if ga == 0.0 {
        (fa, ha, 1.0, 0.0, 1.0, 0.0)
    } else if ga > fa && fa / ga < EPS {
        let small = if ha > 1.0 {
            fa / (ga / ha)
        } else {
            (fa / ga) * ha
        };
        (ga, small, 1.0, ht / g, ft / g, 1.0)
    } else {
        let d = fa - ha;
        let l = if d == fa { 1.0 } else { d / fa };
        let m = g / ft;
        let t = 2.0 - l;
        let mm = m * m;
        let s = (t * t + mm).sqrt();
        let r = if l == 0.0 {
            m.abs()
        } else {
            (l * l + mm).sqrt()
        };
        let a = 0.5 * (s + r);
        let tangent = if mm == 0.0 {
            if l == 0.0 {
                2.0_f64.copysign(ft) * sign(g)
            } else {
                g / d.copysign(ft) + m / t
            }
        } else {
            (m / (s + t) + m / (r + l)) * (1.0 + a)
        };
        let length = (sq(tangent) + 4.0).sqrt();
        let crt = 2.0 / length;
        let srt = tangent / length;
        (
            fa * a,
            ha / a,
            (crt + srt * m) / a,
            (ht / ft) * srt / a,
            crt,
            srt,
        )
    };
    let (cl, sl, cr, sr) = if swap {
        (srt, crt, slt, clt)
    } else {
        (clt, slt, crt, srt)
    };
    let orientation = if ga > fa {
        sign(sr) * sign(cl) * sign(g)
    } else if swap {
        sign(sr) * sign(sl) * sign(h)
    } else {
        sign(cr) * sign(cl) * sign(f)
    };
    (
        large.copysign(orientation),
        small.copysign(orientation * sign(f) * sign(h)),
        cl,
        sl,
        cr,
        sr,
    )
}
