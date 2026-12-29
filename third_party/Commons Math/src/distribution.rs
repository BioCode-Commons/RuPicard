// Adapted in Rust from Apache Commons Math 3.6.1. See LICENSE.txt and NOTICE.txt.
//! Discrete distributions and normal statistics for the native callers.
use crate::{error::MathError, random::RandomGenerator, special::regularized_beta};

/// Inverse probability calculation from Commons Math 3.6.1.
#[derive(Debug, Clone, Copy)]
pub struct NormalDistribution {
    mean: f64,
    standard_deviation: f64,
}

impl NormalDistribution {
    pub const fn standard() -> Self {
        Self {
            mean: 0.0,
            standard_deviation: 1.0,
        }
    }

    pub fn new(mean: f64, standard_deviation: f64) -> Result<Self, &'static str> {
        if standard_deviation <= 0.0 {
            return Err("Standard deviation must be positive.");
        }
        Ok(Self {
            mean,
            standard_deviation,
        })
    }

    pub fn inverse_cumulative_probability(&self, p: f64) -> Result<f64, MathError> {
        // The Java comparisons reject out-of-range numbers but allow NaN.
        if !p.is_nan() && !(0.0..=1.0).contains(&p) {
            return Err(MathError::Probability);
        }
        Ok(self.mean
            + self.standard_deviation
                * std::f64::consts::SQRT_2
                * crate::special::erf_inv(2.0 * p - 1.0))
    }
}

/// NormalDistribution.density from Apache Commons Math 3.5. The bandwidth
/// is shared by all pairs in a GATK kernel, while the mean varies per row.
#[derive(Clone, Copy)]
pub struct NormalDensity35 {
    sd: f64,
    log_sd_plus_half_log_2pi: f64,
}

impl NormalDensity35 {
    pub fn new(sd: f64) -> Result<Self, &'static str> {
        use crate::special::fast_log_35;
        if sd <= 0. {
            return Err("Standard deviation must be positive.");
        }
        Ok(Self {
            sd,
            log_sd_plus_half_log_2pi: fast_log_35(sd)
                + 0.5 * fast_log_35(2. * std::f64::consts::PI),
        })
    }

    pub fn density(&self, mean: f64, x: f64) -> f64 {
        let z = (x - mean) / self.sd;
        crate::special::fast_exp_35(-0.5 * z * z - self.log_sd_plus_half_log_2pi)
    }

    pub fn log_density(&self, mean: f64, x: f64) -> f64 {
        let z = (x - mean) / self.sd;
        -0.5 * z * z - self.log_sd_plus_half_log_2pi
    }

    /// NormalDistribution.cumulativeProbability, Commons Math 3.5.
    pub fn cumulative_probability(&self, mean: f64, x: f64) -> Result<f64, MathError> {
        let dev = x - mean;
        if dev.abs() > 40.0 * self.sd {
            return Ok(if dev < 0.0 { 0.0 } else { 1.0 });
        }
        let z = dev / (self.sd * std::f64::consts::SQRT_2);
        Ok(0.5 * (1.0 + crate::special::erf_35(z)?))
    }
}

/// LogNormalDistribution, Commons Math 3.5. The argument is the mean
/// and standard deviation of the logarithm, not the original variable.
#[derive(Clone, Copy)]
pub struct LogNormalDistribution35 {
    scale: f64,
    shape: f64,
}

impl LogNormalDistribution35 {
    pub fn new(scale: f64, shape: f64) -> Result<Self, &'static str> {
        if shape <= 0.0 {
            return Err("Shape must be positive.");
        }
        Ok(Self { scale, shape })
    }

    pub fn cumulative_probability(&self, x: f64) -> Result<f64, MathError> {
        if x <= 0.0 {
            return Ok(0.0);
        }
        let dev = crate::special::fast_log_35(x) - self.scale;
        if dev.abs() > 40.0 * self.shape {
            return Ok(if dev < 0.0 { 0.0 } else { 1.0 });
        }
        let z = dev / (self.shape * std::f64::consts::SQRT_2);
        Ok(0.5 + 0.5 * crate::special::erf_35(z)?)
    }

    pub fn numerical_mean(&self) -> f64 {
        crate::special::fast_exp_35(self.scale + self.shape * self.shape / 2.0)
    }

    pub fn numerical_variance(&self) -> f64 {
        let square = self.shape * self.shape;
        crate::exponential::expm1_nonnegative_35(square)
            * crate::special::fast_exp_35(2.0 * self.scale + square)
    }
}

#[derive(Debug, Clone, Copy)]
pub struct BinomialDistribution {
    n: i32,
    p: f64,
}
impl BinomialDistribution {
    pub fn new(n: i32, p: f64) -> Result<Self, MathError> {
        if n < 0 {
            return Err(MathError::NegativeTrials);
        }
        // The Java constructor accepts NaN, whose support endpoints are n and 0.
        if !p.is_nan() && !(0.0..=1.0).contains(&p) {
            return Err(MathError::Probability);
        }
        Ok(Self { n, p })
    }
    /// BinomialDistribution.logProbability in Commons Math 3.5. The
    /// integer saddle-point expansion is shared with 3.6.1.
    pub fn log_probability_35(&self, k: i32) -> f64 {
        if self.n == 0 {
            return if k == 0 { 0.0 } else { f64::NEG_INFINITY };
        }
        if k < 0 || k > self.n {
            return f64::NEG_INFINITY;
        }
        saddle_point_expansion::log_binomial_probability(k, self.n, self.p, 1.0 - self.p)
    }

    /// BinomialDistribution.probability, as loaded by the GATK 4.7 jar.
    pub fn probability_35(&self, k: i32) -> f64 {
        let log_p = self.log_probability_35(k);
        if log_p == f64::NEG_INFINITY {
            0.0
        } else {
            crate::special::fast_exp_35(log_p)
        }
    }

    pub fn cumulative_probability(&self, k: i32) -> Result<f64, MathError> {
        if k < 0 {
            return Ok(0.);
        }
        if k >= self.n {
            return Ok(1.);
        }
        Ok(1. - regularized_beta(self.p, (k + 1) as u32, (self.n - k) as u32)?)
    }
    /// First integer with CDF >= q, using Commons Math's support endpoints.
    pub fn inverse_cumulative_probability(&self, q: f64) -> Result<i32, MathError> {
        // As in Java, NaN passes and gives the upper endpoint.
        if q < 0.0 || q > 1.0 {
            return Err(MathError::Probability);
        }
        let mut lo = if self.p < 1. { 0 } else { self.n };
        if q == 0. {
            return Ok(lo);
        }
        lo -= 1;
        let mut hi = if self.p > 0. { self.n } else { 0 };
        if q == 1. {
            return Ok(hi);
        }
        let mean = f64::from(self.n) * self.p;
        let sd = (mean * (1. - self.p)).sqrt();
        if sd > 0. {
            let scale = ((1. - q) / q).sqrt();
            let lower = mean - scale * sd;
            let upper = mean + (1. / scale) * sd;
            if lower > f64::from(lo) {
                lo = lower.ceil() as i32 - 1;
            }
            if upper < f64::from(hi) {
                hi = upper.ceil() as i32 - 1;
            }
        }
        while lo + 1 < hi {
            let k = ((i64::from(lo) + i64::from(hi)) / 2) as i32;
            let c = self.cumulative_probability(k)?;
            if c.is_nan() {
                return Err(MathError::NonFinite);
            }
            if c >= q {
                hi = k;
            } else {
                lo = k;
            }
        }
        Ok(hi)
    }
    pub fn sample(&self, rng: &mut impl RandomGenerator) -> Result<i32, MathError> {
        self.inverse_cumulative_probability(rng.next_double())
    }
}

/// Non-sampling PoissonDistribution methods from GATK 4.7's Commons Math 3.5.
#[derive(Debug, Clone, Copy)]
pub struct PoissonDistribution35 {
    mean: f64,
}

impl PoissonDistribution35 {
    pub fn new(mean: f64) -> Result<Self, MathError> {
        if mean <= 0.0 {
            return Err(MathError::NonPositiveSize);
        }
        Ok(Self { mean })
    }

    pub fn cumulative_probability(&self, k: i32) -> Result<f64, MathError> {
        match k {
            ..=-1 => Ok(0.0),
            i32::MAX => Ok(1.0),
            _ => crate::special::regularized_gamma_q(
                f64::from(k) + 1.0,
                self.mean,
                1e-12,
                10_000_000,
            ),
        }
    }

    /// AbstractIntegerDistribution.inverseCumulativeProbability. The lower
    /// endpoint is excluded, the upper endpoint is included.
    pub fn inverse_cumulative_probability(&self, q: f64) -> Result<i32, MathError> {
        if q < 0.0 || q > 1.0 {
            return Err(MathError::Probability);
        }
        if q == 0.0 {
            return Ok(0);
        }
        if q == 1.0 {
            return Ok(i32::MAX);
        }
        let mut lo = -1;
        let mut hi = i32::MAX;
        let sd = self.mean.sqrt();
        if self.mean.is_finite() && sd.is_finite() && sd != 0.0 {
            let scale = ((1.0 - q) / q).sqrt();
            let lower = self.mean - scale * sd;
            if lower > f64::from(lo) {
                lo = lower.ceil() as i32 - 1;
            }
            let upper = self.mean + (1.0 / scale) * sd;
            if upper < f64::from(hi) {
                hi = upper.ceil() as i32 - 1;
            }
        }
        while lo + 1 < hi {
            let mut mid = lo.wrapping_add(hi) / 2;
            if mid < lo || mid > hi {
                mid = lo + (hi - lo) / 2;
            }
            let p = self.cumulative_probability(mid)?;
            if p.is_nan() {
                return Err(MathError::NonFinite);
            }
            if p >= q {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        Ok(hi)
    }
}

/// The deterministic part of HypergeometricDistribution used by Fisher's
/// exact test. A normalized nonnegative 2x2 table has population at most
/// 400. The caller handles singleton support without creating a distribution.
#[derive(Debug, Clone, Copy)]
pub struct HypergeometricDistribution {
    number_of_successes: i32,
    number_of_failures: i32,
    sample_size: i32,
    p: f64,
    q: f64,
    p3: f64,
}

impl HypergeometricDistribution {
    pub fn new(
        population_size: i32,
        number_of_successes: i32,
        sample_size: i32,
    ) -> Result<Self, MathError> {
        if population_size <= 0 {
            return Err(MathError::NonPositiveSize);
        }
        if number_of_successes < 0 || sample_size < 0 {
            return Err(MathError::NegativeCount);
        }
        if number_of_successes > population_size || sample_size > population_size {
            return Err(MathError::SampleTooLarge);
        }
        // Both divisions occur in Java. Forming q as 1 - p can change a bit.
        let p = f64::from(sample_size) / f64::from(population_size);
        let q = f64::from(population_size - sample_size) / f64::from(population_size);
        // The same denominator is used at every point of the support.
        let p3 =
            saddle_point_expansion::log_binomial_probability(sample_size, population_size, p, q);
        Ok(Self {
            number_of_successes,
            number_of_failures: population_size - number_of_successes,
            sample_size,
            p,
            q,
            p3,
        })
    }

    /// HypergeometricDistribution.logProbability, in natural logarithms.
    pub fn log_probability(&self, x: i32) -> f64 {
        use saddle_point_expansion::log_binomial_probability;
        let lo = 0.max(self.sample_size - self.number_of_failures);
        let hi = self.number_of_successes.min(self.sample_size);
        if x < lo || x > hi {
            return f64::NEG_INFINITY;
        }
        let p1 = log_binomial_probability(x, self.number_of_successes, self.p, self.q);
        let p2 = log_binomial_probability(
            self.sample_size - x,
            self.number_of_failures,
            self.p,
            self.q,
        );
        p1 + p2 - self.p3
    }
}

// Integer arguments of Commons Math 3.6.1 SaddlePointExpansion. Keep the
// operation order of Loader's expansion, including its stopping condition.
#[allow(clippy::excessive_precision)]
mod saddle_point_expansion {
    use crate::logarithm::ln as log;

    // MathUtils.TWO_PI = 2 * FastMath.PI.
    const TWO_PI: f64 = 2.0 * (105414357.0 / 33554432.0 + 1.984187159361080883e-9);

    fn get_stirling_error(n: i32) -> f64 {
        // Only the even indices of EXACT_STIRLING_ERRORS are reachable.
        const EXACT: [f64; 15] = [
            0.0,
            0.0810614667953272582196702,
            0.0413406959554092940938221,
            0.02767792568499833914878929,
            0.02079067210376509311152277,
            0.01664469118982119216319487,
            0.01387612882307074799874573,
            0.01189670994589177009505572,
            0.010411265261972096497478567,
            0.009255462182712732917728637,
            0.008330563433362871256469318,
            0.007573675487951840794972024,
            0.006942840107209529865664152,
            0.006408994188004207068439631,
            0.005951370112758847735624416,
        ];
        if n < 15 {
            return EXACT[n as usize];
        }
        let z = f64::from(n);
        let z2 = z * z;
        let t = 0.000595238095238095238095238 - 0.0008417508417508417508417508 / z2;
        let t = 0.00079365079365079365079365 - t / z2;
        let t = 0.00277777777777777777778 - t / z2;
        (0.083333333333333333333 - t / z2) / z
    }

    fn get_deviance_part(x: f64, mu: f64) -> f64 {
        let d = x - mu;
        if d.abs() < 0.1 * (x + mu) {
            let v = d / (x + mu);
            let mut s1 = v * d;
            let mut ej = 2.0 * x * v;
            let v2 = v * v;
            let mut j = 1;
            loop {
                let s = s1;
                ej *= v2;
                s1 = s + ej / f64::from(2 * j + 1);
                if s1 == s {
                    return s1;
                }
                j += 1;
            }
        } else {
            x * log(x / mu) + mu - x
        }
    }

    pub(super) fn log_binomial_probability(x: i32, n: i32, p: f64, q: f64) -> f64 {
        let trials = f64::from(n);
        if x == 0 {
            return if p < 0.1 {
                -get_deviance_part(trials, trials * q) - trials * p
            } else {
                trials * log(q)
            };
        }
        if x == n {
            return if q < 0.1 {
                -get_deviance_part(trials, trials * p) - trials * q
            } else {
                trials * log(p)
            };
        }
        let successes = f64::from(x);
        let failures = f64::from(n - x);
        let ret = get_stirling_error(n)
            - get_stirling_error(x)
            - get_stirling_error(n - x)
            - get_deviance_part(successes, trials * p)
            - get_deviance_part(failures, trials * q);
        let f = (TWO_PI * successes * failures) / trials;
        -0.5 * log(f) + ret
    }
}

/// ExponentialDistribution.sample for mean one. The caller supplies the
/// uniform stream, including the Java RandomGeneratorFactory adapter.
pub fn sample_standard_exponential(mut uniform: impl FnMut() -> f64) -> f64 {
    use std::f64::consts::LN_2;
    use std::sync::OnceLock;
    static Q: OnceLock<Vec<f64>> = OnceLock::new();
    let thresholds = Q.get_or_init(|| {
        let mut thresholds = Vec::with_capacity(16);
        let (mut power, mut residual, mut sum) = (1.0_f64, 0.0, 0.0);
        let mut factorial = 1_u64;
        for i in 1..=20_u64 {
            let hi = power * LN_2;
            residual = power.mul_add(LN_2, -hi) + residual * LN_2;
            power = hi + residual;
            residual -= power - hi;
            factorial *= i;
            sum += power / factorial as f64;
            thresholds.push(sum);
            if sum >= 1.0 {
                break;
            }
        }
        thresholds
    });
    let mut a = 0.0;
    let mut u = uniform();
    while u < 0.5 {
        a += thresholds[0];
        u *= 2.0;
    }
    u += u - 1.0;
    if u <= thresholds[0] {
        return a + u;
    }
    let mut smallest = uniform();
    for &q in &thresholds[1..] {
        smallest = smallest.min(uniform());
        if u <= q {
            break;
        }
    }
    a + smallest * thresholds[0]
}

/// TDistribution.cumulativeProbability with positive integer degrees of freedom.
pub fn student_t_cumulative_probability(x: f64, df: i32) -> Result<f64, MathError> {
    if df < 1 {
        return Err(MathError::NonPositiveSize);
    }
    if x == 0.0 {
        return Ok(0.5);
    }
    let df = f64::from(df);
    let t = crate::special::regularized_beta_real(df / (df + x * x), 0.5 * df, 0.5)?;
    Ok(if x < 0.0 { 0.5 * t } else { 1.0 - 0.5 * t })
}

/// BetaDistribution.logDensity for a second shape of one.
pub fn beta_log_density_unit_second_shape(x: f64, alpha: f64) -> Result<f64, MathError> {
    use crate::{logarithm::ln, special::log_gamma};
    if x == 0.0 && alpha < 1.0 {
        // Java: NumberIsTooSmallException.
        return Err(MathError::NonFinite);
    }
    if x <= 0.0 || x >= 1.0 {
        return Ok(f64::NEG_INFINITY);
    }
    let z = log_gamma(alpha) + log_gamma(1.0) - log_gamma(alpha + 1.0);
    Ok((alpha - 1.0) * ln(x) - z)
}

/// GATK 4.7 embeds Commons Math 3.5. BetaDistribution still inherits
/// AbstractRealDistribution.sample there, consuming one uniform draw and
/// inverting the CDF with BrentSolver. Both posterior shapes are integers.
pub fn inverse_beta_35(p: f64, alpha: u32, beta: u32) -> Result<f64, MathError> {
    use crate::special::regularized_beta_35;
    if !(0.0..=1.0).contains(&p) {
        return Err(MathError::Probability);
    }
    if alpha == 0 || beta == 0 {
        return Err(MathError::NonPositiveSize);
    }
    if p == 0.0 {
        return Ok(0.0);
    }
    if p == 1.0 {
        return Ok(1.0);
    }
    let objective = |x| regularized_beta_35(x, alpha, beta).map(|cdf| cdf - p);
    let mid = objective(0.5)?;
    if mid.abs() <= 1e-15 {
        return Ok(0.5);
    }
    if p <= 1e-15 {
        return Ok(0.0);
    }
    let (mut a, mut b, mut fa, mut fb): (f64, f64, f64, f64) = if mid * -p < 0.0 {
        (0.0, 0.5, -p, mid)
    } else {
        if 1.0 - p <= 1e-15 {
            return Ok(1.0);
        }
        (0.5, 1.0, mid, 1.0 - p)
    };
    let (mut c, mut fc) = (a, fa);
    let (mut d, mut e) = (b - a, b - a);
    for _ in 0..i32::MAX {
        if fc.abs() < fb.abs() {
            (a, b, c) = (b, c, b);
            (fa, fb, fc) = (fb, fc, fb);
        }
        let tolerance = 2.0e-14 * b.abs() + 1e-9;
        let m = 0.5 * (c - b);
        if m.abs() <= tolerance || fb.abs().to_bits() <= 1 {
            return Ok(b);
        }
        if e.abs() < tolerance || fa.abs() <= fb.abs() {
            d = m;
            e = d;
        } else {
            let s = fb / fa;
            let (mut numerator, mut denominator) = if a == c {
                (2.0 * m * s, 1.0 - s)
            } else {
                let q = fa / fc;
                let r = fb / fc;
                (
                    s * (2.0 * m * q * (q - r) - (b - a) * (r - 1.0)),
                    (q - 1.0) * (r - 1.0) * (s - 1.0),
                )
            };
            if numerator > 0.0 {
                denominator = -denominator;
            } else {
                numerator = -numerator;
            }
            let last = e;
            e = d;
            if numerator >= 1.5 * m * denominator - (tolerance * denominator).abs()
                || numerator >= (0.5 * last * denominator).abs()
            {
                d = m;
                e = d;
            } else {
                d = numerator / denominator;
            }
        }
        (a, fa) = (b, fb);
        if d.abs() > tolerance {
            b += d;
        } else if m > 0.0 {
            b += tolerance;
        } else {
            b -= tolerance;
        }
        fb = objective(b)?;
        if (fb > 0.0 && fc > 0.0) || (fb <= 0.0 && fc <= 0.0) {
            (c, fc) = (a, fa);
            d = b - a;
            e = d;
        }
    }
    Err(MathError::NoConvergence)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::random::Well19937c;
    #[test]
    fn quantiles_and_support() {
        let dist = BinomialDistribution::new(4, 0.5).unwrap();
        assert!((dist.cumulative_probability(2).unwrap() - 0.6875).abs() < 1e-15);
        assert_eq!(dist.inverse_cumulative_probability(0.5), Ok(2));
        assert_eq!(dist.inverse_cumulative_probability(1.), Ok(4));
        assert_eq!(dist.cumulative_probability(-1), Ok(0.));
        assert_eq!(
            dist.inverse_cumulative_probability(-0.1),
            Err(MathError::Probability)
        );
    }
    #[test]
    fn draw_one_ulp_above_the_zero_count_cdf() {
        struct Fixed;
        impl RandomGenerator for Fixed {
            fn next_u32(&mut self) -> u32 {
                unreachable!()
            }
            fn next_double(&mut self) -> f64 {
                f64::from_bits(0x3fec_d8a2_0d2f_7676)
            }
        }
        let dist = BinomialDistribution::new(2, 0.05055571007070001).unwrap();
        assert_eq!(dist.sample(&mut Fixed), Ok(1));
    }

    #[test]
    fn degenerate_draws_consume_a_double() {
        let mut rng = Well19937c::from_i64(51);
        for (p, v) in [(0., 0), (1., 7)] {
            assert_eq!(
                BinomialDistribution::new(7, p).unwrap().sample(&mut rng),
                Ok(v)
            );
        }
        assert_eq!(rng.next_double(), 0.960406052784996);
    }
}
