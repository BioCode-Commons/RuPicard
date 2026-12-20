// Adapted in Rust from Apache Commons Math 3.6.1. See LICENSE.txt and NOTICE.txt.
//! Pearson goodness-of-fit statistics, with the Commons Math rescaling threshold.
use crate::{error::MathError, special::chi_cdf};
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
