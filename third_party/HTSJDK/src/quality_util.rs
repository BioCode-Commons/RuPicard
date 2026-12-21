//! HTSJDK QualityUtil operations used by Picard SAM error metrics.

use commons_math::logarithm::log10;
use rupicard_jdk::java::lang::math::round_f64;

pub struct QualityUtil;

impl QualityUtil {
    /// An ulp of error in the logarithm can move a score across a half-integer.
    /// Use the compensated logarithm and retain the Java long-to-int narrowing.
    #[allow(non_snake_case)]
    pub fn getPhredScoreFromErrorProbability(probability: f64) -> i32 {
        round_f64(-10.0 * log10(probability)) as i32
    }
}

#[cfg(test)]
mod tests {
    use super::QualityUtil;

    #[test]
    fn rounding_boundaries_in_both_directions() {
        for (bits, score) in [
            (0x3fd6_b543_37bc_3b66, 4),
            (0x3fcc_a7d7_67c0_30d6, 7),
            (0x3fb6_d0e6_f32e_6ea3, 11),
        ] {
            assert_eq!(
                QualityUtil::getPhredScoreFromErrorProbability(f64::from_bits(bits)),
                score
            );
        }
    }

    #[test]
    fn unrestricted_probabilities_follow_java_narrowing() {
        for (p, expected) in [
            (0., -1),
            (-0., -1),
            (-1., 0),
            (f64::NAN, 0),
            (f64::INFINITY, 0),
            (0.01, 20),
            (10., -10),
        ] {
            assert_eq!(QualityUtil::getPhredScoreFromErrorProbability(p), expected);
        }
    }
}
