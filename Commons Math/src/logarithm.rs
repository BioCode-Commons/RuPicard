// Adapted in Rust from Apache Commons Math 3.6.1. See LICENSE.txt and NOTICE.txt.
//! Compensated logarithms for the large coefficients in the binomial CDF.
//! Compute the 10-bit anchors once in Rust using integer arithmetic.
use std::sync::OnceLock;
const SPLIT: f64 = 1073741824.;
fn split(top: f64, extra: f64) -> (f64, f64) {
    let t = top * SPLIT;
    let hi = (top + t) - t;
    (hi, top - hi + extra)
}
fn anchors() -> &'static [(f64, f64); 1024] {
    static VALUES: OnceLock<[(f64, f64); 1024]> = OnceLock::new();
    VALUES.get_or_init(|| {
        std::array::from_fn(|k| {
            // ln(1+k/1024) = 2 atanh(k/(2048+k)). Keep 110 fractional bits.
            const UNIT: i128 = 1 << 110;
            let num = k as i128;
            let den = 2048 + num;
            let mut t = UNIT * num / den;
            let mut sum = 0;
            let mut odd = 1;
            while t != 0 {
                sum += t / odd;
                t = t * num / den * num / den;
                odd += 2;
            }
            let scaled = sum * 2;
            let hi = split(scaled as f64 / (UNIT as f64), 0.).0;
            let lo = (scaled - (hi * (UNIT as f64)) as i128) as f64 / (UNIT as f64);
            (hi, lo)
        })
    })
}
fn log_parts(x: f64, precise: bool) -> (f64, f64) {
    if !x.is_normal() || x <= 0. {
        return (x.ln(), 0.);
    }
    let bits = x.to_bits();
    let exponent = ((bits >> 52) as i32 - 1023) as f64;
    let idx = ((bits >> 42) & 1023) as usize;
    let (mh, ml) = anchors()[idx];
    let num = (bits & ((1 << 42) - 1)) as f64;
    let den = (((1024 + idx) as u64) << 42) as f64;
    let eps = num / den;
    let (lh, ll) = if precise {
        let (a, b) = split(eps, 0.);
        let b = b + ((num - a * den) - b * den) / den;
        const COEF: [(f64, f64); 6] = [
            (1., -6.032174644509064e-23),
            (-0.25, -0.25),
            (0.3333333134651184, 1.9868161777724352e-8),
            (-0.2499999701976776, -2.957007209750105e-8),
            (0.19999954104423523, 1.5830993332061267e-10),
            (-0.16624879837036133, -2.6033824355191673e-8),
        ];
        let multiply = |(u, v): (f64, f64)| split(u * a, u * b + v * a + v * b);
        let mut acc = COEF[5];
        for &(c, d) in COEF[..5].iter().rev() {
            let (u, v) = multiply(acc);
            acc = split(u + c, v + d);
        }
        multiply(acc)
    } else {
        let mut y = -0.16624882440418567;
        for c in [
            0.19999954120254515,
            -0.2499999997677497,
            0.3333333333332802,
            -0.5,
            1.,
        ] {
            y = y * eps + c;
        }
        (eps * y, 0.)
    };
    let mut hi = 0.693_147_063_255_310_1 * exponent;
    let mut lo = 0.;
    for v in [mh, lh, 1.173_046_352_508_234_8e-7 * exponent, ml, ll] {
        let sum = hi + v;
        lo -= sum - hi - v;
        hi = sum;
    }
    (hi, lo)
}
pub(crate) fn ln(x: f64) -> f64 {
    if (0.99..=1.01).contains(&x) {
        return x.ln();
    }
    let (h, l) = log_parts(x, false);
    h + l
}
pub(crate) fn ln1p(x: f64) -> f64 {
    if x.abs() <= 1e-6 {
        return ((x * (1. / 3.) - 0.5) * x + 1.) * x;
    }
    let arg = 1. + x;
    if arg <= 0. || !arg.is_finite() {
        return x.ln_1p();
    }
    let r = -((arg - 1.) - x) / arg;
    let (h, l) = log_parts(arg, true);
    ((0.5 * r + 1.) * r + l) + h
}
/// Retain the low part until the final rounding for logarithms that are
/// subsequently combined with terms of opposite signs in a KL sum.
pub fn natural_log(x: f64) -> f64 {
    if x <= 0.0 || !x.is_normal() || (0.99..=1.01).contains(&x) {
        return x.ln();
    }
    let (h, l) = log_parts(x, true);
    h + l
}

/// Convert the compensated natural logarithm to base 10. Preserve both
/// multiplication and log residuals until the final addition. This matters
/// when a caller subtracts a nearly equal logarithm from the result.
pub fn log10(x: f64) -> f64 {
    if x <= 0.0 || !x.is_normal() || (0.99..=1.01).contains(&x) {
        return x.log10();
    }
    const HIGH: f64 = std::f64::consts::LOG10_E;
    // Residual of 1/ln(10) after rounding to binary64.
    const LOW: f64 = 1.098319650216765e-17;
    let (h, l) = log_parts(x, true);
    let product = h * HIGH;
    let residual = h.mul_add(HIGH, -product) + (h * LOW + l * HIGH);
    product + residual
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn compensated_logs() {
        for x in [1e-300, 0.0001, 0.1, 0.5, 0.999, 1., 9., 1000000.] {
            assert!((ln(x) - x.ln()).abs() <= 2. * f64::EPSILON * x.ln().abs());
            assert!((ln1p(x) - x.ln_1p()).abs() <= 2. * f64::EPSILON * x.ln_1p().abs());
        }
    }
}
