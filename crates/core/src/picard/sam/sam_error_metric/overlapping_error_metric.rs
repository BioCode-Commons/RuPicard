//! Port of `picard/sam/SamErrorMetric/OverlappingErrorMetric.java` (owner: T31).

use super::error_metric::ErrorMetric;
use std::ops::{Deref, DerefMut};

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct OverlappingErrorMetric {
    metric: ErrorMetric,
    pub NUM_BASES_WITH_OVERLAPPING_READS: i64,
    pub NUM_DISAGREES_WITH_REFERENCE_ONLY: i64,
    pub DISAGREES_WITH_REFERENCE_ONLY_Q: i32,
    pub NUM_DISAGREES_WITH_REF_AND_MATE: i64,
    pub DISAGREES_WITH_REF_AND_MATE_ONLY_Q: i32,
    pub NUM_THREE_WAYS_DISAGREEMENT: i64,
    pub THREE_WAYS_DISAGREEMENT_ONLY_Q: i32,
}

impl Deref for OverlappingErrorMetric {
    type Target = ErrorMetric;

    fn deref(&self) -> &Self::Target {
        &self.metric
    }
}

impl DerefMut for OverlappingErrorMetric {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.metric
    }
}

#[allow(non_snake_case)]
impl OverlappingErrorMetric {
    pub fn calculateDerivedFields(&mut self) {
        let overlapping = self.NUM_BASES_WITH_OVERLAPPING_READS;
        self.DISAGREES_WITH_REFERENCE_ONLY_Q =
            self.computeQScoreWithTotal(self.NUM_DISAGREES_WITH_REFERENCE_ONLY, overlapping);
        self.DISAGREES_WITH_REF_AND_MATE_ONLY_Q =
            self.computeQScoreWithTotal(self.NUM_DISAGREES_WITH_REF_AND_MATE, overlapping);
        self.THREE_WAYS_DISAGREEMENT_ONLY_Q =
            self.computeQScoreWithTotal(self.NUM_THREE_WAYS_DISAGREEMENT, overlapping);
    }

    pub fn with_values(
        covariate: Option<String>,
        total_bases: i64,
        overlapping_bases: i64,
        disagree_with_ref_and_mate: i64,
        disagree_with_reference_only: i64,
        three_ways_disagreement: i64,
    ) -> Self {
        Self {
            metric: ErrorMetric::with_values(covariate, total_bases),
            NUM_BASES_WITH_OVERLAPPING_READS: overlapping_bases,
            NUM_DISAGREES_WITH_REFERENCE_ONLY: disagree_with_reference_only,
            DISAGREES_WITH_REFERENCE_ONLY_Q: 0,
            NUM_DISAGREES_WITH_REF_AND_MATE: disagree_with_ref_and_mate,
            DISAGREES_WITH_REF_AND_MATE_ONLY_Q: 0,
            NUM_THREE_WAYS_DISAGREEMENT: three_ways_disagreement,
            THREE_WAYS_DISAGREEMENT_ONLY_Q: 0,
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
    fn constructor_order_differs_from_field_order_and_all_scores_use_overlap() {
        let mut row = OverlappingErrorMetric::with_values(Some("A".into()), 999, 99, 0, 1, 10);
        assert_eq!(row.NUM_DISAGREES_WITH_REFERENCE_ONLY, 1);
        assert_eq!(row.NUM_DISAGREES_WITH_REF_AND_MATE, 0);
        row.calculateDerivedFields();
        assert_eq!(row.DISAGREES_WITH_REFERENCE_ONLY_Q, 20);
        assert_eq!(row.DISAGREES_WITH_REF_AND_MATE_ONLY_Q, 50);
        assert_eq!(row.THREE_WAYS_DISAGREEMENT_ONLY_Q, 10);
        assert_eq!(row.TOTAL_BASES, 999);
    }
}
