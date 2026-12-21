//! Port of `picard/illumina/IlluminaLaneMetrics.java` (owner: T33B).

use crate::picard::metrics::multilevel_metrics::{MetricBean, metric_fields};

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct IlluminaLaneMetrics {
    pub CLUSTER_DENSITY: Option<f64>,
    pub LANE: Option<i64>,
}

impl IlluminaLaneMetrics {
    pub fn new() -> Self {
        Self::default()
    }

    #[allow(non_snake_case)]
    pub const fn getExtension() -> &'static str {
        "illumina_lane_metrics"
    }
}

impl MetricBean for IlluminaLaneMetrics {
    const CLASS: &'static str = "picard.illumina.IlluminaLaneMetrics";
    metric_fields!(CLUSTER_DENSITY, LANE,);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn boxed_columns_preserve_missing_values() {
        let default = IlluminaLaneMetrics::new();
        assert_eq!(default.CLUSTER_DENSITY, None);
        assert_eq!(default.LANE, None);
        let row = IlluminaLaneMetrics {
            CLUSTER_DENSITY: Some(-0.0),
            LANE: None,
        };
        let read = IlluminaLaneMetrics::from_metric_base(&row.to_metric_base()).unwrap();
        assert_eq!(
            read.CLUSTER_DENSITY.unwrap().to_bits(),
            (-0.0_f64).to_bits()
        );
        assert_eq!(read.LANE, None);
        assert_eq!(IlluminaLaneMetrics::getExtension(), "illumina_lane_metrics");
    }
}
