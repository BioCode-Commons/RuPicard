//! Port of `picard/sam/SamErrorMetric/BaseErrorMetric.java` (owner: T31).

use super::error_metric::ErrorMetric;
use std::ops::{Deref, DerefMut};

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct BaseErrorMetric {
    metric: ErrorMetric,
    pub ERROR_BASES: i64,
    pub Q_SCORE: i32,
}

impl Deref for BaseErrorMetric {
    type Target = ErrorMetric;

    fn deref(&self) -> &Self::Target {
        &self.metric
    }
}

impl DerefMut for BaseErrorMetric {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.metric
    }
}

#[allow(non_snake_case)]
impl BaseErrorMetric {
    pub fn calculateDerivedFields(&mut self) {
        self.Q_SCORE = self.computeQScore(self.ERROR_BASES);
    }

    pub fn with_values(covariate: Option<String>, total_bases: i64, error_bases: i64) -> Self {
        Self {
            metric: ErrorMetric::with_values(covariate, total_bases),
            ERROR_BASES: error_bases,
            Q_SCORE: 0,
        }
    }

    pub fn new() -> Self {
        Self::default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn score_uses_the_current_total_and_error_counts() {
        let mut row = BaseErrorMetric::with_values(Some(String::new()), 99, 1);
        assert_eq!(row.COVARIATE.as_deref(), Some(""));
        assert_eq!(row.Q_SCORE, 0);
        row.calculateDerivedFields();
        assert_eq!(row.Q_SCORE, 20);
        row.TOTAL_BASES = 999;
        row.ERROR_BASES = 0;
        row.calculateDerivedFields();
        assert_eq!(row.Q_SCORE, 60);
    }
}
