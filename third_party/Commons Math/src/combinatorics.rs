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

/// CombinatoricsUtils.checkBinomial. A negative `k` passes, as in Java.
fn check_binomial(n: i32, k: i32) -> Result<(), MathError> {
    if n < k {
        return Err(MathError::SampleTooLarge);
    }
    if n < 0 {
        return Err(MathError::NegativeCount);
    }
    Ok(())
}

/// CombinatoricsUtils.binomialCoefficient, an error for a result exceeding i64::MAX. For a
/// negative `k` no factor is multiplied: the result is one, or zero for `n` = 0 and `k` = -1.
pub fn binomial_coefficient(n: i32, k: i32) -> Result<i64, MathError> {
    check_binomial(n, k)?;
    if n == k || k == 0 {
        return Ok(1);
    }
    if k == 1 || k == n - 1 {
        return Ok(i64::from(n));
    }
    let k = if k > n / 2 { n - k } else { k };
    let mut value = 1_i64;
    for j in 1..=k {
        let next = i128::from(value) * i128::from(n - k + j) / i128::from(j);
        value = i64::try_from(next).map_err(|_| MathError::Overflow)?;
    }
    Ok(value)
}

/// CombinatoricsUtils.binomialCoefficientDouble. Convert the exact integer
/// for small n. For larger n, divide each factor before multiplying.
pub fn binomial_coefficient_double(n: i32, k: i32) -> Result<f64, MathError> {
    if n < 67 {
        return Ok(binomial_coefficient(n, k)? as f64);
    }
    check_binomial(n, k)?;
    let k = if k > n / 2 { n - k } else { k };
    // Each factor is at least two after symmetry reduction.
    if k >= 1024 {
        return Ok(f64::INFINITY);
    }
    let mut product = 1.0;
    for i in 1..=k {
        product *= f64::from(n - k + i) / f64::from(i);
    }
    Ok((product + 0.5).floor())
}

/// CombinatoricsUtils.binomialCoefficientLog. Keep the integral, rounded
/// product and log-sum paths distinct at Commons Math's original cutoffs.
pub fn binomial_coefficient_log(n: i32, k: i32) -> Result<f64, MathError> {
    use crate::logarithm::ln;
    if n < 1030 {
        return Ok(ln(binomial_coefficient_double(n, k)?));
    }
    check_binomial(n, k)?;
    if n == k || k == 0 {
        return Ok(0.0);
    }
    if k == 1 || k == n - 1 {
        return Ok(ln(f64::from(n)));
    }
    let k = if k > n / 2 { n - k } else { k };
    if k < 0 {
        // Java accepts negative k. The sum is empty unless its starting
        // index wraps to a nonpositive value, whose log decides the result.
        let first = n.wrapping_sub(k).wrapping_add(1);
        return Ok(if first > 0 { 0.0 } else { ln(f64::from(first)) });
    }
    // At i32::MAX Java's counter wraps and the loop never ends.
    // Keep the finite sum through n here.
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
    fn double_matches_java_at_product_boundaries() {
        for (n, k, bits) in [
            (66, 33, 0x43d9_0c23_fa46_b93a),
            (67, 33, 0x43e8_add8_2789_72bc),
            (1029, 514, 0x7fe9_739f_88dc_9677),
            (1030, 500, f64::INFINITY.to_bits()),
            (i32::MAX, 1024, f64::INFINITY.to_bits()),
        ] {
            for k in [k, n - k] {
                assert_eq!(binomial_coefficient_double(n, k).unwrap().to_bits(), bits);
            }
        }
        assert_eq!(binomial_coefficient_double(0, -1), Ok(0.0));
        assert_eq!(binomial_coefficient_double(67, -1), Ok(1.0));
        assert_eq!(
            binomial_coefficient_double(-1, 0),
            Err(MathError::SampleTooLarge)
        );
    }

    #[test]
    fn log_at_integer_limits() {
        assert_eq!(binomial_coefficient_log(1030, -1), Ok(0.0));
        assert!(binomial_coefficient_log(1030, i32::MIN).unwrap().is_nan());
        assert!(binomial_coefficient_log(i32::MAX - 1, -1).unwrap().is_nan());
        assert_eq!(
            binomial_coefficient_log(i32::MAX, 2).unwrap().to_bits(),
            0x4045_2417_db03_7f38
        );
    }

    #[test]
    fn exact_and_checked() {
        assert_eq!(binomial_coefficient(0, 0), Ok(1));
        assert_eq!(binomial_coefficient(66, 33), Ok(7219428434016265740));
        assert_eq!(binomial_coefficient(67, 33), Err(MathError::Overflow));
        assert_eq!(binomial_coefficient(4, 5), Err(MathError::SampleTooLarge));
        assert_eq!(binomial_coefficient(17, 2), binomial_coefficient(17, 15));
    }
}
