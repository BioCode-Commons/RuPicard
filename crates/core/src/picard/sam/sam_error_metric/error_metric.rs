//! Port of `picard/sam/SamErrorMetric/ErrorMetric.java` (owner: T31).

use rupicard_htsjdk::quality_util::QualityUtil;
use std::sync::atomic::{AtomicU64, Ordering};

// The prior belongs to the class. Existing metrics see new values at scoring time.
static PRIOR_ERROR: AtomicU64 = AtomicU64::new(0.001_f64.to_bits());

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct ErrorMetric {
    pub COVARIATE: Option<String>,
    pub TOTAL_BASES: i64,
}

#[allow(non_snake_case)]
impl ErrorMetric {
    pub fn with_values(covariate: Option<String>, total_bases: i64) -> Self {
        Self {
            COVARIATE: covariate,
            TOTAL_BASES: total_bases,
        }
    }

    pub fn new() -> Self {
        Self::default()
    }

    pub fn setPriorError(prior_error: f64) {
        PRIOR_ERROR.store(prior_error.to_bits(), Ordering::Relaxed);
    }

    pub fn prior_error() -> f64 {
        f64::from_bits(PRIOR_ERROR.load(Ordering::Relaxed))
    }

    pub fn computeQScore(&self, errors: i64) -> i32 {
        self.computeQScoreWithTotal(errors, self.TOTAL_BASES)
    }

    pub fn computeQScoreWithTotal(&self, errors: i64, total: i64) -> i32 {
        // Java promotes each long before addition, including Long.MAX_VALUE.
        let probability = (errors as f64 + Self::prior_error()) / (total as f64 + 1.0);
        QualityUtil::getPhredScoreFromErrorProbability(probability)
    }

    /// Inherited from MergeableMetricBase, which has no derived fields.
    pub fn calculateDerivedFields(&mut self) {}
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn uninitialized_fields_and_unrestricted_probabilities() {
        let mut metric = ErrorMetric::new();
        metric.calculateDerivedFields();
        assert_eq!(metric.COVARIATE, None);
        assert_eq!(metric.TOTAL_BASES, 0);
        assert_eq!(metric.computeQScore(0), 30);
        // A negative probability and a zero denominator go through HTSJDK.
        assert_eq!(metric.computeQScore(-1), 0);
        assert_eq!(metric.computeQScoreWithTotal(0, -1), 0);
        assert_eq!(metric.computeQScoreWithTotal(0, i64::MAX), 220);
        assert_eq!(metric.computeQScoreWithTotal(i64::MAX, i64::MAX), 0);
    }
}
