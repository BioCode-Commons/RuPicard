//! Port of `picard/analysis/BaseDistributionByCycleMetrics.java` (owner: T10).

// The two existing collectors still use this private adapter and constants.
// Remove the adapter when both collectors construct native rows directly.
use rupicard_boundary::value::Value;

pub(super) const CLASS: &str = "picard.analysis.BaseDistributionByCycleMetrics";
pub(super) const COLUMNS: &str = "READ_END\tCYCLE\tPCT_A\tPCT_C\tPCT_G\tPCT_T\tPCT_N";

/// Numeric fields in MetricsFile's public field order.
pub(super) struct BaseDistributionByCycleMetrics {
    pub(super) read_end: i32,
    pub(super) cycle: i32,
    pub(super) percentages: [f64; 5],
}

impl BaseDistributionByCycleMetrics {
    pub(super) fn values(self) -> impl Iterator<Item = Value> {
        [Value::Int(self.read_end), Value::Int(self.cycle)]
            .into_iter()
            .chain(self.percentages.map(Value::double))
    }
}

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
