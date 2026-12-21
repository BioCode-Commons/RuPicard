//! Port of `picard/analysis/RrbsCpgDetailMetrics.java` (owner: T30).

use crate::picard::metrics::multilevel_metrics::{MetricBean, MultilevelMetrics, metric_fields};

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct RrbsCpgDetailMetrics {
    pub SEQUENCE_NAME: Option<String>,
    pub POSITION: Option<i32>,
    pub TOTAL_SITES: Option<i32>,
    pub CONVERTED_SITES: Option<i32>,
    pub PCT_CONVERTED: Option<f64>,
    pub multilevel: MultilevelMetrics,
}

impl RrbsCpgDetailMetrics {
    pub fn new() -> Self {
        Self::default()
    }
}

impl std::ops::Deref for RrbsCpgDetailMetrics {
    type Target = MultilevelMetrics;
    fn deref(&self) -> &Self::Target {
        &self.multilevel
    }
}
impl std::ops::DerefMut for RrbsCpgDetailMetrics {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.multilevel
    }
}

impl MetricBean for RrbsCpgDetailMetrics {
    const CLASS: &'static str = "picard.analysis.RrbsCpgDetailMetrics";
    metric_fields!(
        SEQUENCE_NAME,
        POSITION,
        TOTAL_SITES,
        CONVERTED_SITES,
        PCT_CONVERTED,
        SAMPLE,
        LIBRARY,
        READ_GROUP,
    );
}
