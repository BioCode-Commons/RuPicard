// Adapted in Rust from Apache Commons Math 3.6.1. See LICENSE.txt and NOTICE.txt.
//! `Gamma`, `Beta` and `Erf` of Commons Math 3.6.1, with Java's order of operations.
//! A name with `_35` belongs to Commons Math 3.5. The two versions differ here only in
//! `FastMath.exp` of results beyond the largest double.
use crate::error::MathError;
use crate::exponential::fast_exp;
pub use crate::exponential::fast_exp_35;
use crate::logarithm::{ln, ln1p};

/// Gamma.logGamma.
#[allow(clippy::excessive_precision)]
pub fn log_gamma(x: f64) -> f64 {
    const LANCZOS: [f64; 15] = [
        0.99999999999999709182,
        57.156235665862923517,
        -59.597960355475491248,
        14.136097974741747174,
        -0.49191381609762019978,
        3.3994649984811888699e-5,
        4.6523628927048575665e-5,
        -9.8374475304879564677e-5,
        1.5808870322491248884e-4,
        -2.1026444172410488319e-4,
        2.1743961811521264320e-4,
        -1.6431810653676389022e-4,
        8.4418223983852743293e-5,
        -2.6190838401581408670e-5,
        3.6899182659531622704e-6,
    ];
    if x.is_nan() || x <= 0.0 {
        return f64::NAN;
    }
    if x < 0.5 {
        return log_gamma_1p(x) - ln(x);
    }
    if x <= 2.5 {
        return log_gamma_1p((x - 0.5) - 0.5);
    }
    if x <= 8.0 {
        let n = (x - 1.5).floor() as i32;
        let mut prod = 1.0;
        for i in 1..=n {
            prod *= x - f64::from(i);
        }
        return log_gamma_1p(x - f64::from(n + 1)) + ln(prod);
    }
    let mut sum = 0.0;
    for i in (1..LANCZOS.len()).rev() {
        sum += LANCZOS[i] / (x + i as f64);
    }
    let tmp = x + 607.0 / 128.0 + 0.5;
    (x + 0.5) * ln(tmp) - tmp + HALF_LOG_TWO_PI + ln((sum + LANCZOS[0]) / x)
}

/// logGamma1p via NSWC's two rational approximations to invGamma1pm1.
/// Evaluation order matters on both sides of t=0.
#[allow(clippy::excessive_precision)]
fn log_gamma_1p(x: f64) -> f64 {
    -ln1p(inv_gamma_1pm1(x))
}

#[allow(clippy::excessive_precision)]
fn inv_gamma_1pm1(x: f64) -> f64 {
    const B: [f64; 9] = [
        1.0,
        2.03610414066806987300e-1,
        2.66205348428949217746e-2,
        4.93944979382446875238e-4,
        -8.51419432440314906588e-6,
        -6.43045481779353022248e-6,
        9.92641840672773722196e-7,
        -6.07761895722825260739e-8,
        1.95755836614639731882e-10,
    ];
    const P: [f64; 7] = [
        6.116095104481415817861e-9,
        6.871674113067198736152e-9,
        6.820161668496170657918e-10,
        4.686843322948848031080e-11,
        1.572833027710446286995e-12,
        -1.249441572276366213222e-13,
        4.343529937408594255178e-15,
    ];
    const Q: [f64; 5] = [
        1.0,
        3.056961078365221025009e-1,
        5.464213086042296536016e-2,
        4.956830093825887312020e-3,
        2.692369466186361192876e-4,
    ];
    const C: [f64; 13] = [
        -6.55878071520253881077019515145390e-1,
        -4.20026350340952355290039348754298e-2,
        1.66538611382291489501700795102105e-1,
        -4.21977345555443367482083012891874e-2,
        -9.62197152787697356211492167234820e-3,
        7.21894324666309954239501034044657e-3,
        -1.16516759185906511211397108401839e-3,
        -2.15241674114950972815729963053648e-4,
        1.28050282388116186153198626328164e-4,
        -2.01348547807882386556893914210218e-5,
        -1.25049348214267065734535947383309e-6,
        1.13302723198169588237412962033074e-6,
        -2.05633841697760710345015413002057e-7,
    ];
    let t = if x <= 0.5 { x } else { (x - 0.5) - 0.5 };
    let horner = |coefficients: &[f64], start: f64| {
        coefficients.iter().rev().fold(start, |acc, &c| c + t * acc)
    };
    if t < 0.0 {
        let a = 6.11609510448141581788e-9 + t * 6.24730830116465516210e-9;
        let c = -0.422784335098467139393487909917598 + t * horner(&C, a / horner(&B, 0.0));
        if x > 0.5 {
            t * c / x
        } else {
            x * ((c + 0.5) + 0.5)
        }
    } else {
        // Binary64 value of Commons Math's 0.577215664901532860606512090082402.
        const C0: f64 = f64::from_bits(0x3fe2_788c_fc6f_b619);
        let c = C0 + t * horner(&C, horner(&P, 0.0) / horner(&Q, 0.0));
        if x > 0.5 {
            (t / x) * ((c - 0.5) - 0.5)
        } else {
            x * c
        }
    }
}

/// The default tolerance of `Gamma` and `Beta`.
const EPSILON: f64 = 1e-14;
const HALF_LOG_TWO_PI: f64 = 0.9189385332046727;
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
    let t = (10. / b) * (10. / b);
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
/// Beta.logGammaSum with each reduced shape in [1, 2].
fn log_gamma_sum(a: f64, b: f64) -> f64 {
    let x = (a - 1.) + (b - 1.);
    if x <= 0.5 {
        log_gamma_1p(1. + x)
    } else if x <= 1.5 {
        log_gamma_1p(x) + ln1p(x)
    } else {
        log_gamma_1p(x - 1.) + ln(x * (1. + x))
    }
}

/// Beta.logBeta of Commons Math 3.5, equal to that of 3.6.1.
pub fn log_beta_35(p: f64, q: f64) -> f64 {
    log_beta(p, q)
}

fn log_beta(p: f64, q: f64) -> f64 {
    if !(p > 0. && q > 0.) {
        return f64::NAN;
    }
    let mut a = p.min(q);
    let mut b = p.max(q);
    if a >= 10. {
        let h = a / b;
        let t = (10. / a) * (10. / a);
        let w = DELTA.iter().rev().fold(0., |w, &c| t * w + c) / a + remainder(a, b);
        return subtract(
            (-0.5 * ln(b) + HALF_LOG_TWO_PI) + w,
            -(a - 0.5) * ln(h / (1. + h)),
            b * ln1p(h),
        );
    }
    if a > 2. {
        let mut pa = 1.;
        if b > 1000. {
            let n = (a - 1.).floor() as i32;
            for _ in 0..n {
                a -= 1.;
                pa *= a / (1. + a / b);
            }
            return (ln(pa) - f64::from(n) * ln(b)) + (log_gamma(a) + log_gamma_ratio(a, b));
        }
        while a > 2. {
            a -= 1.;
            let h = a / b;
            pa *= h / (1. + h);
        }
        if b >= 10. {
            return (ln(pa) + log_gamma(a)) + log_gamma_ratio(a, b);
        }
        let pb = reduce_larger_shape(a, &mut b);
        return (ln(pa) + ln(pb)) + (log_gamma(a) + (log_gamma(b) - log_gamma_sum(a, b)));
    }
    if b >= 10. {
        return log_gamma(a) + log_gamma_ratio(a, b);
    }
    if a < 1. {
        return ln(gamma(a) * gamma(b) / gamma(a + b));
    }
    if b > 2. {
        let pb = reduce_larger_shape(a, &mut b);
        return ln(pb) + (log_gamma(a) + (log_gamma(b) - log_gamma_sum(a, b)));
    }
    (log_gamma(a) + log_gamma(b)) - log_gamma_sum(a, b)
}

/// Takes ones from `b` until it is at most two, and returns the factor for the beta function.
fn reduce_larger_shape(a: f64, b: &mut f64) -> f64 {
    let mut product = 1.;
    while *b > 2. {
        *b -= 1.;
        product *= *b / (a + *b);
    }
    product
}

fn guarded(v: f64) -> f64 {
    if v.abs() <= 1e-50 { 1e-50 } else { v }
}
/// ContinuedFraction.evaluate, the modified Lentz recurrence. Keep the two divisions in this
/// order, including the positive substitution for a denominator very close to zero.
fn fraction(
    initial: f64,
    coeff: impl Fn(i32) -> (f64, f64),
    epsilon: f64,
    max_iterations: i32,
) -> Result<f64, MathError> {
    let mut value = guarded(initial);
    let mut c = value;
    let mut d = 0.;
    for i in 1..max_iterations {
        let (a, b) = coeff(i);
        d = 1. / guarded(a + b * d);
        c = guarded(a + b / c);
        let step = c * d;
        value *= step;
        if !value.is_finite() {
            return Err(MathError::NonFinite);
        }
        if (step - 1.).abs() < epsilon {
            return Ok(value);
        }
    }
    Err(MathError::NoConvergence)
}

/// ChiSquaredDistribution.cumulativeProbability of Commons Math 3.5 for positive integral
/// degrees of freedom.
pub fn chi_square_cdf_35(degrees_of_freedom: usize, statistic: f64) -> Result<f64, MathError> {
    if degrees_of_freedom == 0 {
        return Err(MathError::NonPositiveSize);
    }
    chi_square_cdf(degrees_of_freedom, statistic)
}

/// ChiSquaredDistribution(1).cumulativeProbability of Commons Math 3.5.
pub fn chi_square_one_cdf_35(statistic: f64) -> Result<f64, MathError> {
    chi_square_cdf(1, statistic)
}

/// ChiSquaredDistribution.cumulativeProbability: a gamma distribution of scale 2.
pub(crate) fn chi_square_cdf(degrees_of_freedom: usize, statistic: f64) -> Result<f64, MathError> {
    if statistic <= 0.0 {
        return Ok(0.0);
    }
    let shape = degrees_of_freedom as f64 / 2.0;
    regularized_gamma_p(shape, statistic / 2.0, EPSILON, i32::MAX)
}

/// Gamma.regularizedGammaP.
fn regularized_gamma_p(
    a: f64,
    x: f64,
    epsilon: f64,
    max_iterations: i32,
) -> Result<f64, MathError> {
    if a.is_nan() || x.is_nan() || a <= 0.0 || x < 0.0 {
        return Ok(f64::NAN);
    }
    if x == 0.0 {
        return Ok(0.0);
    }
    if x >= a + 1.0 {
        return Ok(1.0 - regularized_gamma_q(a, x, epsilon, max_iterations)?);
    }
    let mut n = 0;
    let mut term = 1.0 / a;
    let mut sum = term;
    while (term / sum).abs() > epsilon && n < max_iterations && sum < f64::INFINITY {
        n += 1;
        term *= x / (a + f64::from(n));
        sum += term;
    }
    if n >= max_iterations {
        return Err(MathError::NoConvergence);
    }
    if sum.is_infinite() {
        return Ok(1.0);
    }
    Ok(fast_exp(-x + a * ln(x) - log_gamma(a)) * sum)
}

/// Gamma.regularizedGammaQ.
pub(crate) fn regularized_gamma_q(
    a: f64,
    x: f64,
    epsilon: f64,
    max_iterations: i32,
) -> Result<f64, MathError> {
    if a.is_nan() || x.is_nan() || a <= 0.0 || x < 0.0 {
        return Ok(f64::NAN);
    }
    if x == 0.0 {
        return Ok(1.0);
    }
    if x < a + 1.0 {
        return Ok(1.0 - regularized_gamma_p(a, x, epsilon, max_iterations)?);
    }
    let fraction = fraction(
        1.0 - a + x,
        |i| {
            let n = f64::from(i);
            (2.0 * n + 1.0 - a + x, n * (a - n))
        },
        epsilon,
        max_iterations,
    )?;
    Ok(fast_exp(-x + a * ln(x) - log_gamma(a)) * (1.0 / fraction))
}

/// Beta.regularizedBeta for positive integer shapes.
pub fn regularized_beta(x: f64, a: u32, b: u32) -> Result<f64, MathError> {
    regularized_beta_real(x, f64::from(a), f64::from(b))
}

/// Beta.regularizedBeta of Commons Math 3.5, equal to that of 3.6.1.
pub fn regularized_beta_35(x: f64, a: u32, b: u32) -> Result<f64, MathError> {
    regularized_beta(x, a, b)
}

/// Beta.regularizedBeta.
pub(crate) fn regularized_beta_real(x: f64, a: f64, b: f64) -> Result<f64, MathError> {
    if !((0.0..=1.0).contains(&x) && a > 0. && b > 0.) {
        return Ok(f64::NAN);
    }
    if x > (a + 1.) / (2. + b + a) && 1. - x <= (b + 1.) / (2. + b + a) {
        return Ok(1. - regularized_beta_real(1. - x, b, a)?);
    }
    let fraction = fraction(
        1.,
        |i| {
            let m = f64::from(i / 2);
            let t = a + 2. * m;
            let num = if i % 2 == 0 {
                m * (b - m) * x / ((t - 1.) * t)
            } else {
                -((a + m) * (a + b + m) * x) / (t * (t + 1.))
            };
            (1., num)
        },
        EPSILON,
        i32::MAX,
    )?;
    Ok(fast_exp(a * ln(x) + b * ln1p(-x) - ln(a) - log_beta(a, b)) / fraction)
}

/// FastMath.log of Commons Math 3.5, equal to that of 3.6.1.
pub fn fast_log_35(x: f64) -> f64 {
    ln(x)
}

/// Commons Math 3.5 FastMath.scalb for the scales used by hypot ([-1023, 1023]).
/// In particular the -1023 case rounds a lost leading bit up, including at ties.
fn scalb_for_hypot_35(d: f64, n: i32) -> f64 {
    if n > -1023 {
        return d * f64::from_bits(((n + 1023) as u64) << 52);
    }
    if d == 0.0 {
        return d;
    }
    let bits = d.to_bits();
    let sign = bits & (1u64 << 63);
    let exponent = ((bits >> 52) & 0x7ff) as i32 + n;
    let mantissa = bits & ((1u64 << 52) - 1);
    if exponent > 0 {
        return f64::from_bits(sign | ((exponent as u64) << 52) | mantissa);
    }
    if exponent <= -53 {
        return f64::from_bits(sign);
    }
    let mantissa = mantissa | (1u64 << 52);
    let round = (mantissa >> -exponent) & 1;
    f64::from_bits(sign | ((mantissa >> (1 - exponent)) + round))
}

/// Preserve FastMath.hypot's two power-of-two scalings and square-root rounding.
pub fn fast_hypot_35(x: f64, y: f64) -> f64 {
    if x.is_infinite() || y.is_infinite() {
        return f64::INFINITY;
    }
    if x.is_nan() || y.is_nan() {
        return f64::NAN;
    }
    let exponent = |d: f64| ((d.to_bits() >> 52) & 0x7ff) as i32 - 1023;
    let (a, b) = (exponent(x), exponent(y));
    if a > b + 27 {
        return x.abs();
    }
    if b > a + 27 {
        return y.abs();
    }
    let middle = (a + b) / 2;
    let sx = scalb_for_hypot_35(x, -middle);
    let sy = scalb_for_hypot_35(y, -middle);
    scalb_for_hypot_35((sx * sx + sy * sy).sqrt(), middle)
}

/// Erf.erf of Commons Math 3.5.
pub fn erf_35(x: f64) -> Result<f64, MathError> {
    if x.abs() > 40. {
        return Ok(if x > 0. { 1. } else { -1. });
    }
    let p = regularized_gamma_p(0.5, x * x, 1e-15, 10_000)?;
    Ok(if x < 0. { -p } else { p })
}

/// Gamma.gamma for the arguments of Beta.logBeta: positive and at most 20.
fn gamma(mut x: f64) -> f64 {
    if x < 1.0 {
        return 1.0 / (x * (1.0 + inv_gamma_1pm1(x)));
    }
    let mut prod = 1.0;
    while x > 2.5 {
        x -= 1.0;
        prod *= x;
    }
    prod / (1.0 + inv_gamma_1pm1(x - 1.0))
}

/// Gamma.digamma of Commons Math 3.6.1. Java calls itself with the argument plus one, and the
/// divisions follow on the way back. A fixed cutoff approximates Java's stack
/// limit, which varies with stack size and compilation.
pub fn digamma(x: f64) -> Result<f64, MathError> {
    if !x.is_finite() {
        return Ok(x);
    }
    if x < DIGAMMA_STACK {
        return Err(MathError::NoConvergence);
    }
    let mut arguments = Vec::new();
    let mut last = x;
    while last < 49.0 && !(last > 0.0 && last <= 1e-5) {
        arguments.push(last);
        last += 1.0;
    }
    let mut result = if last < 49.0 {
        -std::f64::consts::EULER_GAMMA - 1.0 / last
    } else {
        digamma_asymptotic(last)
    };
    for argument in arguments.iter().rev() {
        result -= 1.0 / argument;
    }
    Ok(result)
}

// Bound the work even for arguments so negative that adding one makes no progress.
const DIGAMMA_STACK: f64 = -23_546.0;

#[inline]
fn digamma_asymptotic(x: f64) -> f64 {
    let r = 1.0 / (x * x);
    ln(x) - 0.5 / x - r * (1.0 / 12.0 + r * (1.0 / 120.0 - r / 252.0))
}

/// Erf.erfInv from Commons Math 3.6.1 (Mike Giles' piecewise approximation).
/// Keep the two factors and Horner steps separate to preserve binary64 rounding.
#[allow(clippy::excessive_precision)]
pub fn erf_inv(x: f64) -> f64 {
    let w = -ln((1.0 - x) * (1.0 + x));
    let p = if w < 6.25 {
        let w = w - 3.125;
        let mut p = -3.6444120640178196996e-21;
        p = -1.685059138182016589e-19 + p * w;
        p = 1.2858480715256400167e-18 + p * w;
        p = 1.115787767802518096e-17 + p * w;
        p = -1.333171662854620906e-16 + p * w;
        p = 2.0972767875968561637e-17 + p * w;
        p = 6.6376381343583238325e-15 + p * w;
        p = -4.0545662729752068639e-14 + p * w;
        p = -8.1519341976054721522e-14 + p * w;
        p = 2.6335093153082322977e-12 + p * w;
        p = -1.2975133253453532498e-11 + p * w;
        p = -5.4154120542946279317e-11 + p * w;
        p = 1.051212273321532285e-09 + p * w;
        p = -4.1126339803469836976e-09 + p * w;
        p = -2.9070369957882005086e-08 + p * w;
        p = 4.2347877827932403518e-07 + p * w;
        p = -1.3654692000834678645e-06 + p * w;
        p = -1.3882523362786468719e-05 + p * w;
        p = 0.0001867342080340571352 + p * w;
        p = -0.00074070253416626697512 + p * w;
        p = -0.0060336708714301490533 + p * w;
        p = 0.24015818242558961693 + p * w;
        1.6536545626831027356 + p * w
    } else if w < 16.0 {
        let w = w.sqrt() - 3.25;
        let mut p = 2.2137376921775787049e-09;
        p = 9.0756561938885390979e-08 + p * w;
        p = -2.7517406297064545428e-07 + p * w;
        p = 1.8239629214389227755e-08 + p * w;
        p = 1.5027403968909827627e-06 + p * w;
        p = -4.013867526981545969e-06 + p * w;
        p = 2.9234449089955446044e-06 + p * w;
        p = 1.2475304481671778723e-05 + p * w;
        p = -4.7318229009055733981e-05 + p * w;
        p = 6.8284851459573175448e-05 + p * w;
        p = 2.4031110387097893999e-05 + p * w;
        p = -0.0003550375203628474796 + p * w;
        p = 0.00095328937973738049703 + p * w;
        p = -0.0016882755560235047313 + p * w;
        p = 0.0024914420961078508066 + p * w;
        p = -0.0037512085075692412107 + p * w;
        p = 0.005370914553590063617 + p * w;
        p = 1.0052589676941592334 + p * w;
        3.0838856104922207635 + p * w
    } else if !w.is_infinite() {
        let w = w.sqrt() - 5.0;
        let mut p = -2.7109920616438573243e-11;
        p = -2.5556418169965252055e-10 + p * w;
        p = 1.5076572693500548083e-09 + p * w;
        p = -3.7894654401267369937e-09 + p * w;
        p = 7.6157012080783393804e-09 + p * w;
        p = -1.4960026627149240478e-08 + p * w;
        p = 2.9147953450901080826e-08 + p * w;
        p = -6.7711997758452339498e-08 + p * w;
        p = 2.2900482228026654717e-07 + p * w;
        p = -9.9298272942317002539e-07 + p * w;
        p = 4.5260625972231537039e-06 + p * w;
        p = -1.9681778105531670567e-05 + p * w;
        p = 7.5995277030017761139e-05 + p * w;
        p = -0.00021503011930044477347 + p * w;
        p = -0.00013871931833623122026 + p * w;
        p = 1.0103004648645343977 + p * w;
        4.8499064014085844221 + p * w
    } else {
        f64::INFINITY
    };
    p * x
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn digamma_work_limit() {
        assert!(digamma(-23_546.0).is_ok());
        assert_eq!(
            digamma((-23_546.0_f64).next_down()),
            Err(MathError::NoConvergence)
        );
    }
}
