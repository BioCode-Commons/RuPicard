// Adapted in Rust from Apache Commons Math 3.6.1. See LICENSE.txt and NOTICE.txt.
//! Pearson goodness-of-fit, legacy rank statistics, and batch sample moments.
use crate::{error::MathError, special::chi_cdf};

/// Unweighted batch Mean.evaluate, with a second pass to correct rounding
/// in the initial estimate. Keep the original input order in both passes.
pub struct Mean;

impl Mean {
    pub fn evaluate(values: &[f64]) -> f64 {
        if values.is_empty() {
            return f64::NAN;
        }
        let n = values.len() as f64;
        let mean = values.iter().fold(0.0, |sum, x| sum + x) / n;
        mean + values.iter().fold(0.0, |sum, x| sum + (x - mean)) / n
    }
}

/// Default bias-corrected, unweighted Variance.evaluate.
pub struct Variance;

impl Variance {
    pub fn evaluate(values: &[f64]) -> f64 {
        if values.is_empty() {
            return f64::NAN;
        }
        if values.len() == 1 {
            return 0.0;
        }
        let mean = Mean::evaluate(values);
        let mut deviations = 0.0;
        let mut squares = 0.0;
        for value in values {
            let d = value - mean;
            squares += d * d;
            deviations += d;
        }
        let n = values.len() as f64;
        (squares - deviations * deviations / n) / (n - 1.0)
    }
}

/// Commons Math 3.6.1 Percentile.EstimationType.LEGACY on finite observations.
pub struct Percentile {
    quantile: f64,
}

impl Percentile {
    pub fn new(quantile: f64) -> Result<Self, &'static str> {
        if !(0.0 < quantile && quantile <= 100.0) {
            return Err("Percentile must be in (0, 100].");
        }
        Ok(Self { quantile })
    }

    /// Input must be in ascending order. A caller taking multiple quantiles
    /// of the same data can share a single sorted array.
    pub fn evaluate_sorted_counts(&self, work: &[i32]) -> f64 {
        self.evaluate_sorted(work)
    }

    /// As with counts, callers supply finite values in ascending order.
    /// Integer and double observations use the same rank interpolation.
    pub fn evaluate_sorted<T: Copy>(&self, work: &[T]) -> f64
    where
        f64: From<T>,
    {
        let length = work.len();
        if length == 0 {
            return f64::NAN;
        }
        if length == 1 {
            return f64::from(work[0]);
        }
        let p = self.quantile / 100.0;
        let pos = if p == 1.0 {
            length as f64
        } else {
            p * (length + 1) as f64
        };
        if pos < 1.0 {
            return f64::from(work[0]);
        }
        if pos >= length as f64 {
            return f64::from(work[length - 1]);
        }
        let fpos = pos.floor();
        let int_pos = fpos as usize;
        let dif = pos - fpos;
        let lower = f64::from(work[int_pos - 1]);
        let upper = f64::from(work[int_pos]);
        lower + dif * (upper - lower)
    }
}

pub fn chi_square(expected: &[f64], observed: &[i64]) -> Result<f64, MathError> {
    if expected.len() < 2 {
        return Err(MathError::TooFewBins);
    }
    if expected.len() != observed.len() {
        return Err(MathError::LengthMismatch);
    }
    if expected.iter().any(|&x| x <= 0.) {
        return Err(MathError::InvalidExpected);
    }
    if observed.iter().any(|&x| x < 0) {
        return Err(MathError::NegativeCount);
    }
    let (mut e, mut o) = (0_f64, 0_f64);
    for (&a, &b) in expected.iter().zip(observed) {
        e += a;
        o += b as f64;
    }
    let ratio = if (e - o).abs() > 1e-5 { o / e } else { 1. };
    let mut sum = 0.;
    for (&a, &b) in expected.iter().zip(observed) {
        let scaled = ratio * a;
        let delta = b as f64 - scaled;
        sum += delta * delta / scaled;
    }
    Ok(sum)
}
/// Keep the original subtraction, including rounding to zero in the extreme tail.
pub fn chi_square_test(expected: &[f64], observed: &[i64]) -> Result<f64, MathError> {
    let stat = chi_square(expected, observed)?;
    Ok(1. - chi_cdf(expected.len() - 1, stat / 2.)?)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rescale_and_tail() {
        assert_eq!(chi_square(&[1., 1.], &[8, 12]), Ok(0.8));
        assert!(
            (chi_square_test(&[1., 1.], &[8, 12]).unwrap() - 0.37109336952269756).abs() < 1e-14
        );
        assert_eq!(chi_square_test(&[1., 2., 1.], &[4, 8, 4]), Ok(1.));
        assert_eq!(chi_square_test(&[1., 1.], &[200, 0]), Ok(0.));
        assert!(chi_square_test(&[1., 1.], &[0, 0]).unwrap().is_nan());
    }
    #[test]
    fn reject_bad_counts() {
        assert_eq!(
            chi_square_test(&[0., 1.], &[1, 2]),
            Err(MathError::InvalidExpected)
        );
        assert_eq!(
            chi_square_test(&[1., 1.], &[1, -2]),
            Err(MathError::NegativeCount)
        );
    }
}
