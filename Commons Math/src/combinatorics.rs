// Adapted in Rust from Apache Commons Math 3.6.1. See LICENSE.txt and NOTICE.txt.
//! Combinatorial functions with Java long range checks.
use crate::error::MathError;
/// Compute n choose k exactly, returning an error for a result exceeding i64::MAX.
pub fn binomial_coefficient(n: i32, k: i32) -> Result<i64, MathError> {
    if n < 0 || k < 0 {
        return Err(MathError::NegativeCount);
    }
    if k > n {
        return Err(MathError::SampleTooLarge);
    }
    let k = k.min(n - k);
    let mut value = 1_i64;
    for j in 1..=k {
        let next = i128::from(value) * i128::from(n - k + j) / i128::from(j);
        value = i64::try_from(next).map_err(|_| MathError::Overflow)?;
    }
    Ok(value)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_and_checked() {
        assert_eq!(binomial_coefficient(0, 0), Ok(1));
        assert_eq!(binomial_coefficient(66, 33), Ok(7219428434016265740));
        assert_eq!(binomial_coefficient(67, 33), Err(MathError::Overflow));
        assert_eq!(binomial_coefficient(4, 5), Err(MathError::SampleTooLarge));
        assert_eq!(binomial_coefficient(17, 2), binomial_coefficient(17, 15));
    }
}
