//! Port of `picard/analysis/BaseDistributionByCycleMetrics.java` (owner: T10).

use crate::picard::metrics::multilevel_metrics::{MetricBean, metric_fields};

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct BaseDistributionByCycleMetricsRow {
    pub READ_END: i32,
    pub CYCLE: i32,
    pub PCT_A: f64,
    pub PCT_C: f64,
    pub PCT_G: f64,
    pub PCT_T: f64,
    pub PCT_N: f64,
}

impl BaseDistributionByCycleMetricsRow {
    pub fn new() -> Self {
        Self::default()
    }
}

impl MetricBean for BaseDistributionByCycleMetricsRow {
    const CLASS: &'static str = "picard.analysis.BaseDistributionByCycleMetrics";
    metric_fields!(READ_END, CYCLE, PCT_A, PCT_C, PCT_G, PCT_T, PCT_N,);
}
