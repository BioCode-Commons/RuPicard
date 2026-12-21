//! Port of `picard/analysis/GcBiasDetailMetrics.java` (owner: T12).

use crate::picard::metrics::multilevel_metrics::{MetricBean, MultilevelMetrics, metric_fields};

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct GcBiasDetailMetrics {
    pub ACCUMULATION_LEVEL: Option<String>,
    pub READS_USED: Option<String>,
    pub GC: i32,
    pub WINDOWS: i32,
    pub READ_STARTS: i64,
    pub MEAN_BASE_QUALITY: i32,
    pub NORMALIZED_COVERAGE: f64,
    pub ERROR_BAR_WIDTH: f64,
    pub multilevel: MultilevelMetrics,
}

impl GcBiasDetailMetrics {
    pub fn new() -> Self {
        Self::default()
    }
}

impl std::ops::Deref for GcBiasDetailMetrics {
    type Target = MultilevelMetrics;
    fn deref(&self) -> &Self::Target {
        &self.multilevel
    }
}
impl std::ops::DerefMut for GcBiasDetailMetrics {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.multilevel
    }
}

impl MetricBean for GcBiasDetailMetrics {
    const CLASS: &'static str = "picard.analysis.GcBiasDetailMetrics";
    metric_fields!(
        ACCUMULATION_LEVEL,
        READS_USED,
        GC,
        WINDOWS,
        READ_STARTS,
        MEAN_BASE_QUALITY,
        NORMALIZED_COVERAGE,
        ERROR_BAR_WIDTH,
        SAMPLE,
        LIBRARY,
        READ_GROUP,
    );
}
