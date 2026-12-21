//! Port of `picard/analysis/TheoreticalSensitivityMetrics.java` (owner: U-THEO).

use crate::picard::metrics::multilevel_metrics::{MetricBean, metric_fields};

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct TheoreticalSensitivityMetrics {
    pub ALLELE_FRACTION: f64,
    pub THEORETICAL_SENSITIVITY: f64,
    pub THEORETICAL_SENSITIVITY_Q: i32,
    pub LOG_ODDS_THRESHOLD: f64,
    pub SAMPLE_SIZE: i32,
}

impl TheoreticalSensitivityMetrics {
    pub fn new() -> Self {
        Self::default()
    }
}

impl MetricBean for TheoreticalSensitivityMetrics {
    const CLASS: &'static str = "picard.analysis.TheoreticalSensitivityMetrics";
    metric_fields!(
        ALLELE_FRACTION,
        THEORETICAL_SENSITIVITY,
        THEORETICAL_SENSITIVITY_Q,
        LOG_ODDS_THRESHOLD,
        SAMPLE_SIZE,
    );
}
