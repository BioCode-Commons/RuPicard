// Adapted in Rust from Apache Commons Math 3.6.1. See LICENSE.txt and NOTICE.txt.
//! Special functions for binomial probabilities and chi-square tests.
use crate::error::MathError;
use crate::logarithm::{ln, ln1p};
pub use crate::logarithm::{log10, natural_log};
const EPSILON: f64 = 1e-14;
// Stirling remainder coefficients in the scaling of Apache's Beta.DELTA.
const DELTA: [f64; 15] = [
    0.08333333333333333,
    -0.00002777777777777778,
    7.936507936507937e-8,
    -5.952380952380953e-10,
    8.417508417508329e-12,
    -1.917526917518546e-13,
    6.410256405103255e-15,
    -2.955065141253382e-16,
    1.7964371635940225e-17,
    -1.3922896466162779e-18,
    1.338028550140209e-19,
    -1.542460098679661e-20,
    1.9770199298095743e-21,
    -2.3406566479399704e-22,
    1.713480149663986e-23,
];
fn remainder(a: f64, b: f64) -> f64 {
    let h = a / b;
    let p = h / (1. + h);
    let q = 1. / (1. + h);
    let mut s = [1.; 15];
    for i in 1..15 {
        s[i] = 1. + (q + q * q * s[i - 1]);
    }
    let t = (10. / b).powi(2);
    let mut w = DELTA[14] * s[14];
    for i in (0..14).rev() {
        w = t * w + DELTA[i] * s[i];
    }
    w * p / b
}
fn subtract(w: f64, u: f64, v: f64) -> f64 {
    if u <= v { (w - u) - v } else { (w - v) - u }
}
fn log_gamma_ratio(a: f64, b: f64) -> f64 {
    subtract(
        remainder(a, b),
        (b + (a - 0.5)) * ln1p(a / b),
        a * (ln(b) - 1.),
    )
}
// Positive integral shapes only. Reduction ends at Gamma(1) or Gamma(2).
fn log_beta(p: f64, q: f64) -> f64 {
    let mut a = p.min(q);
    let mut b = p.max(q);
    if a >= 10. {
        let h = a / b;
        let t = (10. / a).powi(2);
        let w = DELTA.iter().rev().fold(0., |w, &c| t * w + c) / a + remainder(a, b);
        return subtract(
            (-0.5 * ln(b) + 0.9189385332046727) + w,
            -(a - 0.5) * ln(h / (1. + h)),
            b * ln1p(h),
        );
    }
    let mut pa = 1.;
    if a > 2. && b > 1000. {
        let n = a - 1.;
        while a > 1. {
            a -= 1.;
            pa *= a / (1. + a / b);
        }
        return (ln(pa) - n * ln(b)) + log_gamma_ratio(a, b);
    }
    while a > 2. {
        a -= 1.;
        let h = a / b;
        pa *= h / (1. + h);
    }
    if b >= 10. {
        return ln(pa) + log_gamma_ratio(a, b);
    }
    let mut pb = 1.;
    while b > 2. {
        b -= 1.;
        pb *= b / (a + b);
    }
    let sum = if a + b == 4. {
        6_f64.ln()
    } else if a + b == 3. {
        std::f64::consts::LN_2
    } else {
        0.
    };
    (ln(pa) + ln(pb)) - sum
}
fn guarded(v: f64) -> f64 {
    if v.abs() <= 1e-50 { 1e-50 } else { v }
}
// Modified Lentz recurrence. Keep the two divisions in this order, including
// the positive substitution for a denominator very close to zero.
fn fraction(initial: f64, coeff: impl Fn(i32) -> (f64, f64)) -> Result<f64, MathError> {
    let mut value = guarded(initial);
    let mut c = value;
    let mut d = 0.;
    for i in 1..i32::MAX {
        let (a, b) = coeff(i);
        d = 1. / guarded(a + b * d);
        c = guarded(a + b / c);
        let step = c * d;
        value *= step;
        if !value.is_finite() {
            return Err(MathError::NonFinite);
        }
        if (step - 1.).abs() < EPSILON {
            return Ok(value);
        }
    }
    Err(MathError::NoConvergence)
}
/// Regularized incomplete beta I_x(a,b) for positive integer shapes.
pub fn regularized_beta(x: f64, a: u32, b: u32) -> Result<f64, MathError> {
    if a == 0 || b == 0 || !(0.0..=1.0).contains(&x) {
        return Ok(f64::NAN);
    }
    if x == 0. || x == 1. {
        return Ok(x);
    }
    let (af, bf) = (f64::from(a), f64::from(b));
    if x > (af + 1.) / (2. + bf + af) && (1. - x) <= (bf + 1.) / (2. + bf + af) {
        return Ok(1. - regularized_beta(1. - x, b, a)?);
    }
    let (a, b) = (af, bf);
    let cf = fraction(1., |i| {
        let m = f64::from(i / 2);
        let t = a + 2. * m;
        let num = if i % 2 == 0 {
            m * (b - m) * x / ((t - 1.) * t)
        } else {
            -((a + m) * (a + b + m) * x) / (t * (t + 1.))
        };
        (1., num)
    })?;
    Ok((a * ln(x) + b * ln1p(-x) - ln(a) - log_beta(a, b)).exp() / cf)
}
// Gamma shapes from positive chi-square degrees of freedom are exact half-integers.
fn log_gamma_half(df: usize) -> f64 {
    let a = (df as f64) * 0.5;
    if a >= 10. {
        let t = (10. / a).powi(2);
        let correction = DELTA.iter().rev().fold(0., |w, &c| t * w + c) / a;
        return (a - 0.5) * ln(a) - a + 0.9189385332046727 + correction;
    }
    let (mut y, mut s) = if df % 2 == 1 {
        (0.5_f64, 0.5723649429247001)
    } else {
        (1.0_f64, 0.0)
    };
    while y < a {
        s += ln(y);
        y += 1.;
    }
    s
}
pub(crate) fn chi_cdf(df: usize, x: f64) -> Result<f64, MathError> {
    if x.is_nan() || x < 0. {
        return Ok(f64::NAN);
    }
    if x == 0. {
        return Ok(0.);
    }
    if x.is_infinite() {
        return Err(MathError::NonFinite);
    }
    let a = (df as f64) * 0.5;
    let factor = (-x + a * ln(x) - log_gamma_half(df)).exp();
    if x >= a + 1. {
        let cf = fraction(1. - a + x, |i| {
            let n = f64::from(i);
            (2. * n + 1. - a + x, n * (a - n))
        })?;
        return Ok(1. - factor * (1. / cf));
    }
    let mut term = 1. / a;
    let mut sum = term;
    for i in 1..i32::MAX {
        if (term / sum).abs() <= EPSILON {
            return Ok(factor * sum);
        }
        term *= x / (a + f64::from(i));
        sum += term;
        if sum.is_infinite() {
            return Ok(1.);
        }
    }
    Err(MathError::NoConvergence)
}
