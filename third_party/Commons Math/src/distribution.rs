// Adapted in Rust from Apache Commons Math 3.6.1. See LICENSE.txt and NOTICE.txt.
//! Binomial distribution with inverse-CDF sampling.
use crate::{error::MathError, random::RandomGenerator, special::regularized_beta};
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
        if !(0.0..=1.0).contains(&q) {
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
