//! Port of `picard/sam/SamErrorMetric/IndelErrorMetric.java` (owner: T31).

use super::base_error_metric::BaseErrorMetric;
use std::ops::{Deref, DerefMut};

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct IndelErrorMetric {
    metric: BaseErrorMetric,
    pub NUM_INSERTIONS: i64,
    pub NUM_INSERTED_BASES: i64,
    pub INSERTIONS_Q: i32,
    pub NUM_DELETIONS: i64,
    pub NUM_DELETED_BASES: i64,
    pub DELETIONS_Q: i32,
}

impl Deref for IndelErrorMetric {
    type Target = BaseErrorMetric;

    fn deref(&self) -> &Self::Target {
        &self.metric
    }
}

impl DerefMut for IndelErrorMetric {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.metric
    }
}

#[allow(non_snake_case)]
impl IndelErrorMetric {
    pub fn calculateDerivedFields(&mut self) {
        // Picard scores events and leaves the inherited Q_SCORE untouched.
        self.INSERTIONS_Q = self.computeQScoreWithTotal(self.NUM_INSERTIONS, self.TOTAL_BASES);
        self.DELETIONS_Q = self.computeQScoreWithTotal(self.NUM_DELETIONS, self.TOTAL_BASES);
    }

    pub fn with_values(
        covariate: Option<String>,
        total_bases: i64,
        inserts: i64,
        inserted_bases: i64,
        deletions: i64,
        deleted_bases: i64,
    ) -> Self {
        let errors = inserted_bases.wrapping_add(deleted_bases);
        Self {
            metric: BaseErrorMetric::with_values(covariate, total_bases, errors),
            NUM_INSERTIONS: inserts,
            NUM_INSERTED_BASES: inserted_bases,
            INSERTIONS_Q: 0,
            NUM_DELETIONS: deletions,
            NUM_DELETED_BASES: deleted_bases,
            DELETIONS_Q: 0,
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
    fn wrapped_base_count_is_set_once_and_events_have_separate_scores() {
        let mut row = IndelErrorMetric::with_values(None, 99, 1, i64::MAX, 10, 1);
        assert_eq!(row.ERROR_BASES, i64::MIN);
        row.Q_SCORE = 42;
        row.NUM_INSERTED_BASES = 0;
        row.calculateDerivedFields();
        assert_eq!((row.INSERTIONS_Q, row.DELETIONS_Q), (20, 10));
        assert_eq!(row.ERROR_BASES, i64::MIN);
        assert_eq!(row.Q_SCORE, 42);
    }
}
