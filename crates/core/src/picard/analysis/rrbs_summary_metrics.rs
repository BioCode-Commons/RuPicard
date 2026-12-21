//! Port of `picard/analysis/RrbsSummaryMetrics.java` (owner: T30).

use crate::picard::metrics::multilevel_metrics::{MetricBean, MultilevelMetrics, metric_fields};

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct RrbsSummaryMetrics {
    pub READS_ALIGNED: Option<i32>,
    pub NON_CPG_BASES: Option<i32>,
    pub NON_CPG_CONVERTED_BASES: Option<i32>,
    pub PCT_NON_CPG_BASES_CONVERTED: Option<f64>,
    pub CPG_BASES_SEEN: Option<i32>,
    pub CPG_BASES_CONVERTED: Option<i32>,
    pub PCT_CPG_BASES_CONVERTED: Option<f64>,
    pub MEAN_CPG_COVERAGE: Option<f64>,
    pub MEDIAN_CPG_COVERAGE: Option<i32>,
    pub READS_WITH_NO_CPG: Option<i32>,
    pub READS_IGNORED_SHORT: Option<i32>,
    pub READS_IGNORED_MISMATCHES: Option<i32>,
    pub multilevel: MultilevelMetrics,
}

impl RrbsSummaryMetrics {
    pub fn new() -> Self {
        Self::default()
    }
}

impl std::ops::Deref for RrbsSummaryMetrics {
    type Target = MultilevelMetrics;
    fn deref(&self) -> &Self::Target {
        &self.multilevel
    }
}
impl std::ops::DerefMut for RrbsSummaryMetrics {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.multilevel
    }
}

impl MetricBean for RrbsSummaryMetrics {
    const CLASS: &'static str = "picard.analysis.RrbsSummaryMetrics";
    metric_fields!(
        READS_ALIGNED,
        NON_CPG_BASES,
        NON_CPG_CONVERTED_BASES,
        PCT_NON_CPG_BASES_CONVERTED,
        CPG_BASES_SEEN,
        CPG_BASES_CONVERTED,
        PCT_CPG_BASES_CONVERTED,
        MEAN_CPG_COVERAGE,
        MEDIAN_CPG_COVERAGE,
        READS_WITH_NO_CPG,
        READS_IGNORED_SHORT,
        READS_IGNORED_MISMATCHES,
        SAMPLE,
        LIBRARY,
        READ_GROUP,
    );
}
