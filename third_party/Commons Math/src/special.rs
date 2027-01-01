// Adapted in Rust from Apache Commons Math 3.6.1. See LICENSE.txt and NOTICE.txt.
//! Special functions for binomial probabilities and chi-square tests.
use crate::error::MathError;
use crate::logarithm::{ln, ln1p};
pub use crate::logarithm::{log10, natural_log};

/// Gamma.logGamma for positive real shapes, with the branch points and
/// Lanczos coefficients of Apache Commons Math 3.6.1.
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
    (x + 0.5) * ln(tmp) - tmp + 0.5 * ln(std::f64::consts::TAU) + ln((sum + LANCZOS[0]) / x)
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

/// Commons Math 3.5 Beta.logBeta, including the fractional shape
/// reductions used by GATK's beta-binomial likelihood optimizer.
pub fn log_beta_35(p: f64, q: f64) -> f64 {
    if !(p > 0. && q > 0.) {
        return f64::NAN;
    }
    let mut a = p.min(q);
    let mut b = p.max(q);
    if a >= 10. {
        // The large-shape expansion does not require integral arguments.
        return log_beta(a, b);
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
        let mut pb = 1.;
        while b > 2. {
            b -= 1.;
            pb *= b / (a + b);
        }
        return (ln(pa) + ln(pb)) + (log_gamma(a) + (log_gamma(b) - log_gamma_sum(a, b)));
    }
    if b >= 10. {
        return log_gamma(a) + log_gamma_ratio(a, b);
    }
    if a < 1. {
        return ln(small_gamma(a) * small_gamma(b) / small_gamma(a + b));
    }
    if b > 2. {
        let mut pb = 1.;
        while b > 2. {
            b -= 1.;
            pb *= b / (a + b);
        }
        return ln(pb) + (log_gamma(a) + (log_gamma(b) - log_gamma_sum(a, b)));
    }
    (log_gamma(a) + log_gamma(b)) - log_gamma_sum(a, b)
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
    fraction_with_precision(initial, coeff, EPSILON, i32::MAX)
}

/// Modified Lentz iteration with caller-specified coefficients and convergence bounds.
pub fn fraction_with_precision(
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
/// Commons Math 3.5 Gamma.regularizedGammaQ with the parameters supplied by
/// PoissonDistribution. Its tolerance and iteration limit differ from Beta.
pub(crate) fn regularized_gamma_q_35(
    a: f64,
    x: f64,
    epsilon: f64,
    max_iterations: i32,
) -> Result<f64, MathError> {
    regularized_gamma_35(a, x, epsilon, max_iterations, true)
}

/// Commons Math 3.5 ChiSquaredDistribution.cumulativeProbability for
/// positive integral degrees of freedom. Its GammaDistribution divides
/// the input by scale 2 and calls Gamma.regularizedGammaP with the default
/// tolerance (1e-14) and iteration limit (Integer.MAX_VALUE).
pub fn chi_square_cdf_35(degrees_of_freedom: usize, statistic: f64) -> Result<f64, MathError> {
    if degrees_of_freedom == 0 {
        return Err(MathError::NonPositiveSize);
    }
    if statistic <= 0.0 {
        return Ok(0.0);
    }
    regularized_gamma_35(
        degrees_of_freedom as f64 / 2.0,
        statistic / 2.0,
        EPSILON,
        i32::MAX,
        false,
    )
}

/// P(1/2, x), or its upper complement Q when upper is true.
/// Commons Math 3.5 and Hipparchus 2.0 use these same bounds for Erf.
pub fn regularized_gamma_half_35(x: f64, upper: bool) -> Result<f64, MathError> {
    regularized_gamma_35(0.5, x, 1e-15, 10_000, upper)
}

// At x = a + 1, the P power series switches to the Q continued
// fraction. Keep the complement
// at the original step to preserve rounding in callers of 1 - P.
fn regularized_gamma_35(
    a: f64,
    x: f64,
    epsilon: f64,
    max_iterations: i32,
    upper: bool,
) -> Result<f64, MathError> {
    if a.is_nan() || x.is_nan() || a <= 0.0 || x < 0.0 {
        return Ok(f64::NAN);
    }
    if x == 0.0 {
        return Ok(if upper { 1.0 } else { 0.0 });
    }
    let factor = || fast_exp_35(-x + a * fast_log_35(x) - log_gamma(a));
    if x >= a + 1.0 {
        let fraction = fraction_with_precision(
            1.0 - a + x,
            |i| {
                let n = f64::from(i);
                (2.0 * n + 1.0 - a + x, n * (a - n))
            },
            epsilon,
            max_iterations,
        )?;
        let q = factor() * (1.0 / fraction);
        return Ok(if upper { q } else { 1.0 - q });
    }
    // For x < a + 1, Q is 1 - P evaluated by the power series.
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
    let p = if sum.is_infinite() {
        1.0
    } else {
        factor() * sum
    };
    Ok(if upper { 1.0 - p } else { p })
}

/// Regularized incomplete beta I_x(a,b) for positive integer shapes.
pub fn regularized_beta(x: f64, a: u32, b: u32) -> Result<f64, MathError> {
    integer_beta(x, a, b, f64::exp)
}

/// GATK 4.7's bundled Commons Math 3.5 uses FastMath.exp. Keep this
/// path separate from the existing BinomialDistribution implementation.
pub fn regularized_beta_35(x: f64, a: u32, b: u32) -> Result<f64, MathError> {
    integer_beta(x, a, b, fast_exp_35)
}

fn integer_beta(x: f64, a: u32, b: u32, exp: fn(f64) -> f64) -> Result<f64, MathError> {
    if a == 0 || b == 0 || !(0.0..=1.0).contains(&x) {
        return Ok(f64::NAN);
    }
    if x == 0. || x == 1. {
        return Ok(x);
    }
    let (af, bf) = (f64::from(a), f64::from(b));
    if x > (af + 1.) / (2. + bf + af) && (1. - x) <= (bf + 1.) / (2. + bf + af) {
        return Ok(1. - integer_beta(1. - x, b, a, exp)?);
    }
    beta_fraction(x, af, bf, log_beta(af, bf), exp)
}

fn beta_fraction(
    x: f64,
    a: f64,
    b: f64,
    log_normalization: f64,
    exp: fn(f64) -> f64,
) -> Result<f64, MathError> {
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
    Ok(exp(a * ln(x) + b * ln1p(-x) - ln(a) - log_normalization) / cf)
}

/// FastMath.log used by the copy-ratio likelihood cache.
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

/// Commons Math 3.5 Erf.erf uses P directly for small arguments.
/// Evaluating 1-Q on that branch would lose low bits in the central CDF.
pub fn erf_35(x: f64) -> Result<f64, MathError> {
    if x.is_nan() {
        return Ok(f64::NAN);
    }
    if x.abs() > 40. {
        return Ok(if x > 0. { 1. } else { -1. });
    }
    let z = x * x;
    if z == 0. {
        return Ok(0.);
    }
    let p = regularized_gamma_half_35(z, false)?;
    Ok(if x < 0. { -p } else { p })
}

/// FastMath.exp(x, 0, null) for the GATK 4.7 Commons Math 3.5 path.
/// Build the split anchors once instead of importing a second literal table.
/// Both the table high parts and the final polynomial use the original
/// rounding points, which matter for the subsequent 1 - CDF subtraction.
pub fn fast_exp_35(x: f64) -> f64 {
    exp_with_offset_35(x, false)
}

// Taylor sum through 1/19!, the endpoint of FastMathCalc.slowexp.
// Each term is a 110-bit binary fixed-point number. The same split
// table for k/1024 in [0,1] feeds both exp and expm1.
fn exp_fraction_35(k: usize) -> (f64, f64) {
    use std::sync::OnceLock;
    static FRACTIONS: OnceLock<Vec<(f64, f64)>> = OnceLock::new();
    FRACTIONS.get_or_init(|| {
        (0..=1024)
            .map(|k| {
                const ONE: i128 = 1 << 110;
                let mut term = ONE;
                let mut sum = ONE;
                for i in 1..=19 {
                    term = term * k / (1024 * i);
                    sum += term;
                }
                let hi = sum as f64 / ONE as f64;
                let lo = (sum - (hi * ONE as f64) as i128) as f64 / ONE as f64;
                let part = (hi + hi * 1073741824.) - hi * 1073741824.;
                (part, hi - part + lo)
            })
            .collect()
    })[k]
}

// FastMath.expm1(x>=1) takes one from the high part before adding the
// correction. Preserve the original FastMath.exp order for all callers.
fn exp_with_offset_35(x: f64, subtract_one: bool) -> f64 {
    use std::sync::OnceLock;
    type Pair = (f64, f64);
    fn split((hi, lo): Pair) -> Pair {
        let scale = if hi > 1e298 {
            1.0 / 1073741824.0
        } else {
            1073741824.0
        };
        let part = if hi > 1e298 {
            (hi + hi * scale - hi) / scale
        } else {
            (hi + hi * scale) - hi * scale
        };
        (part, hi - part + lo)
    }
    fn multiply((a, b): Pair, (c, d): Pair) -> Pair {
        let p = a * c;
        let err = a.mul_add(c, -p) + (a * d + b * c);
        let sum = p + err;
        (sum, err - (sum - p))
    }
    static INTEGERS: OnceLock<Vec<Pair>> = OnceLock::new();
    if x.is_nan() {
        return x;
    }
    if x < -746.0 {
        return 0.0;
    }
    let mut n = x as i32;
    if n < -709 {
        return fast_exp_35(x + 40.19140625) / 285040095144011776.0;
    }
    if n == -709 {
        return fast_exp_35(x + 1.494140625) / 4.455505956692757;
    }
    if n > 709 {
        return f64::INFINITY;
    }
    if x < 0.0 {
        n -= 1;
    }
    let integers = INTEGERS.get_or_init(|| {
        let mut result = vec![(1.0, 0.0); 1419];
        let mut pos = (1.0, 0.0);
        let mut neg = (1.0, 0.0);
        for i in 1..=709 {
            pos = multiply(pos, (std::f64::consts::E, 1.4456468917292502e-16));
            neg = multiply(neg, (0.36787944117144233, -1.2428753672788363e-17));
            result[709 + i] = split(pos);
            result[709 - i] = split(neg);
        }
        result
    });
    let k = ((x - f64::from(n)) * 1024.0) as usize;
    let eps = x - (f64::from(n) + k as f64 / 1024.0);
    let mut z = 0.04168701738764507;
    for c in [
        0.1666666505023083,
        0.5000000000042687,
        1.0,
        -3.940510424527919e-20,
    ] {
        z = z * eps + c;
    }
    let (a, b) = integers[(709 + n) as usize];
    let (c, d) = exp_fraction_35(k);
    let high = a * c;
    let low = a * d + b * c + b * d;
    if (high + low).is_infinite() {
        return f64::INFINITY;
    }
    if subtract_one {
        (high - 1.) + ((high + low) * z + low)
    } else {
        (high + low) * z + low + high
    }
}

/// The nonnegative half of FastMath.expm1 needed for shape squared in
/// LogNormalDistribution. Retain the original split and correction order.
pub(crate) fn expm1_nonnegative_35(x: f64) -> f64 {
    if x.is_nan() || x == 0. {
        return x;
    }
    if x >= 1. {
        return exp_with_offset_35(x, true);
    }
    fn split_sum(a: f64, b: f64) -> (f64, f64) {
        let s = a + b;
        let err = -((s - a) - b);
        let scaled = s * 1073741824.;
        let high = (s + scaled) - scaled;
        (high, err + (s - high))
    }
    let k = (x * 1024.) as usize;
    let (hi, lo) = exp_fraction_35(k);
    let (a, b) = split_sum(hi - 1., lo);
    let e = x - k as f64 / 1024.;
    let mut z = 0.008336750013465571;
    for coefficient in [
        0.041666663879186654,
        0.16666666666745392,
        0.49999999999999994,
    ] {
        z = z * e + coefficient;
    }
    let (c, d) = split_sum(e, z * e * e);
    let mut sum = c * a;
    let mut low = 0.;
    for addend in [c * b, d * a, d * b] {
        let next = sum + addend;
        low -= (next - sum) - addend;
        sum = next;
    }
    let next = sum + a;
    low -= (next - a) - sum;
    sum = next;
    for addend in [c, b, d] {
        let next = sum + addend;
        low -= (next - sum) - addend;
        sum = next;
    }
    sum + low
}

/// Gamma.gamma in the small positive domain used by Beta.logBeta when
/// the smaller shape is one half and the larger is below ten.
fn small_gamma(mut x: f64) -> f64 {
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

/// I_x(df/2, 1/2), including the complementary continued fraction.
pub(crate) fn student_beta(x: f64, df: f64) -> Result<f64, MathError> {
    if !(0.0..=1.0).contains(&x) {
        return Ok(f64::NAN);
    }
    if x == 0.0 || x == 1.0 {
        return Ok(x);
    }
    let a = 0.5 * df;
    let lb = if a >= 10.0 {
        log_gamma(0.5) + log_gamma_ratio(0.5, a)
    } else {
        ln(small_gamma(0.5) * small_gamma(a) / small_gamma(a + 0.5))
    };
    if x > (a + 1.0) / (2.5 + a) && 1.0 - x <= 1.5 / (2.5 + a) {
        Ok(1.0 - beta_fraction(1.0 - x, 0.5, a, lb, fast_exp_35)?)
    } else {
        beta_fraction(x, a, 0.5, lb, fast_exp_35)
    }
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
/// ChiSquaredDistribution(1).cumulativeProbability(statistic) with
/// GATK 4.7's Commons Math 3.5 FastMath.exp and Gamma.regularizedGammaP.
/// The observation is unscaled. The shape is 1/2 and scale is 2.
pub fn chi_square_one_cdf_35(statistic: f64) -> Result<f64, MathError> {
    if statistic <= 0. {
        return Ok(0.);
    }
    chi_cdf_using(1, statistic / 2., fast_exp_35)
}

pub(crate) fn chi_cdf(df: usize, x: f64) -> Result<f64, MathError> {
    chi_cdf_using(df, x, f64::exp)
}

fn chi_cdf_using(df: usize, x: f64, exp: fn(f64) -> f64) -> Result<f64, MathError> {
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
    let factor = exp(-x + a * ln(x) - log_gamma_half(df));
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

/// Gamma.digamma in Commons Math 3.6.1. Preserve the order of subtractions
/// when unwinding the recurrence, including at the poles.
pub fn digamma(x: f64) -> f64 {
    if !x.is_finite() {
        return x;
    }
    if x == 0.0 {
        return -1.0 / x;
    }
    if x < 0.0 {
        return digamma_negative(x);
    }
    if x <= 1e-5 {
        // Preserve the exact Commons Math binary64 constant across Rust toolchains.
        const EULER_GAMMA: f64 = f64::from_bits(0x3fe2_788c_fc6f_b619);
        return -EULER_GAMMA - 1.0 / x;
    }
    if x >= 49.0 {
        return digamma_asymptotic(x);
    }

    // At most 49 steps for positive x. Preserve every rounded addition
    // on the way up and the original subtraction order on the way down.
    // Reconstructing a term as (x + offset) can change its low bits.
    let mut stack = [0.0; 49];
    let mut depth = 0;
    let mut current = x;
    while current < 49.0 {
        stack[depth] = current;
        depth += 1;
        current += 1.0;
    }
    let mut result = digamma_asymptotic(current);
    for &argument in stack[..depth].iter().rev() {
        result -= 1.0 / argument;
    }
    result
}

// Repeated additions of one from a negative non-integer to its signed
// fractional part are exact: the binary exponent never increases. Keep
// that last negative argument for the rounded transition across zero.
fn digamma_negative(x: f64) -> f64 {
    let mut argument = x.fract();
    if argument == 0.0 {
        // The recurrence reaches -1 + 1 = +0, regardless of the sign of x.
        return f64::NEG_INFINITY;
    }
    let mut result = digamma(argument + 1.0);
    loop {
        let next = result - 1.0 / argument;
        // All remaining increments have the same sign and smaller magnitude.
        if argument == x || next == result {
            return next;
        }
        argument -= 1.0;
        result = next;
    }
}

#[inline]
fn digamma_asymptotic(x: f64) -> f64 {
    let r = 1.0 / (x * x);
    ln(x) - 0.5 / x - r * (1.0 / 12.0 + r * (1.0 / 120.0 - r / 252.0))
}

/// Erf.erfInv from Commons Math 3.6.1 (Mike Giles' piecewise approximation).
/// Keep the two factors and Horner steps separate to preserve binary64 rounding.
#[allow(clippy::excessive_precision)]
pub fn erf_inv(x: f64) -> f64 {
    let w = -crate::logarithm::erf_inv_log((1.0 - x) * (1.0 + x));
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
