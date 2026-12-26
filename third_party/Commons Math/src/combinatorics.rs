// Adapted in Rust from Apache Commons Math 3.6.1. See LICENSE.txt and NOTICE.txt.
//! Combinatorial functions with Java long range checks.
use crate::error::MathError;

/// CombinatoricsUtils.factorialLog for a nonnegative count.
/// The exact long factorial is converted to double only after multiplication.
pub fn factorial_log(n: u32) -> f64 {
    if n < 21 {
        let product = (2..=u64::from(n)).product::<u64>();
        return crate::logarithm::ln(product as f64);
    }
    (2..=n).fold(0.0, |sum, k| sum + crate::logarithm::ln(f64::from(k)))
}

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

/// CombinatoricsUtils.binomialCoefficientLog. Keep the integral, rounded
/// product and log-sum paths distinct at Commons Math's original cutoffs.
pub fn binomial_coefficient_log(n: i32, k: i32) -> Result<f64, MathError> {
    use crate::logarithm::ln;
    if n < 0 || k < 0 {
        return Err(MathError::NegativeCount);
    }
    if k > n {
        return Err(MathError::SampleTooLarge);
    }
    let k = k.min(n - k);
    if k == 0 {
        return Ok(0.0);
    }
    if k == 1 {
        return Ok(ln(f64::from(n)));
    }
    if n < 67 {
        return Ok(ln(binomial_coefficient(n, k)? as f64));
    }
    if n < 1030 {
        let mut product = 1.0;
        for i in 1..=k {
            product *= f64::from(n - k + i) / f64::from(i);
        }
        return Ok(ln((product + 0.5).floor()));
    }
    let mut sum = 0.0;
    for i in n - k + 1..=n {
        sum += ln(f64::from(i));
    }
    for i in 2..=k {
        sum -= ln(f64::from(i));
    }
    Ok(sum)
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
