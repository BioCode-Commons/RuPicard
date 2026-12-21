//! Port of `picard/analysis/GcBiasSummaryMetrics.java` (owner: T12).

use crate::picard::metrics::multilevel_metrics::{MetricBean, MultilevelMetrics, metric_fields};

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct GcBiasSummaryMetrics {
    pub ACCUMULATION_LEVEL: Option<String>,
    pub READS_USED: Option<String>,
    pub WINDOW_SIZE: i32,
    pub TOTAL_CLUSTERS: i64,
    pub ALIGNED_READS: i64,
    pub AT_DROPOUT: f64,
    pub GC_DROPOUT: f64,
    pub GC_NC_0_19: f64,
    pub GC_NC_20_39: f64,
    pub GC_NC_40_59: f64,
    pub GC_NC_60_79: f64,
    pub GC_NC_80_100: f64,
    pub multilevel: MultilevelMetrics,
}

impl GcBiasSummaryMetrics {
    pub fn new() -> Self {
        Self::default()
    }
}

impl std::ops::Deref for GcBiasSummaryMetrics {
    type Target = MultilevelMetrics;
    fn deref(&self) -> &Self::Target {
        &self.multilevel
    }
}
impl std::ops::DerefMut for GcBiasSummaryMetrics {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.multilevel
    }
}

impl MetricBean for GcBiasSummaryMetrics {
    const CLASS: &'static str = "picard.analysis.GcBiasSummaryMetrics";
    metric_fields!(
        ACCUMULATION_LEVEL,
        READS_USED,
        WINDOW_SIZE,
        TOTAL_CLUSTERS,
        ALIGNED_READS,
        AT_DROPOUT,
        GC_DROPOUT,
        GC_NC_0_19,
        GC_NC_20_39,
        GC_NC_40_59,
        GC_NC_60_79,
        GC_NC_80_100,
        SAMPLE,
        LIBRARY,
        READ_GROUP,
    );
}
