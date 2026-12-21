//! Port of `picard/illumina/IlluminaBasecallingMetrics.java` (owner: T33B).

use crate::picard::metrics::multilevel_metrics::{MetricBean, metric_fields};
use rupicard_jdk::java::lang::double;

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct IlluminaBasecallingMetrics {
    pub LANE: Option<String>,
    pub MOLECULAR_BARCODE_SEQUENCE_1: Option<String>,
    pub MOLECULAR_BARCODE_NAME: Option<String>,
    pub TOTAL_BASES: i64,
    pub PF_BASES: i64,
    pub TOTAL_READS: i64,
    pub PF_READS: i64,
    pub TOTAL_CLUSTERS: i64,
    pub PF_CLUSTERS: i64,
    pub MEAN_CLUSTERS_PER_TILE: f64,
    pub SD_CLUSTERS_PER_TILE: f64,
    pub MEAN_PCT_PF_CLUSTERS_PER_TILE: f64,
    pub SD_PCT_PF_CLUSTERS_PER_TILE: f64,
    pub MEAN_PF_CLUSTERS_PER_TILE: f64,
    pub SD_PF_CLUSTERS_PER_TILE: f64,
}

impl IlluminaBasecallingMetrics {
    pub fn new() -> Self {
        Self::default()
    }

    /// Keep the singular class name, extra STD label and unclosed parenthesis
    /// emitted by the original String.format call. Its %s uses Double.toString.
    #[allow(non_snake_case)]
    pub fn toString(&self) -> String {
        format!(
            concat!(
                "IlluminaBasecallingMetric(Lane:{},Barcode:{},Name:{},",
                "MEAN_CLUSTERS_PER_TILE:{},SD_CLUSTERS_PER_TILE:{},",
                "MEAN_PCT_PF_CLUSTERS_PER_TILE:{},SD_PCT_PF_CLUSTERS_STD_PER_TILE:{},",
                "MEAN_PF_CLUSTERS_PER_TILE:{},SD_PF_CLUSTERS_PER_TILE:{}"
            ),
            self.LANE.as_deref().unwrap_or("null"),
            self.MOLECULAR_BARCODE_SEQUENCE_1
                .as_deref()
                .unwrap_or("null"),
            self.MOLECULAR_BARCODE_NAME.as_deref().unwrap_or("null"),
            double::toString(self.MEAN_CLUSTERS_PER_TILE),
            double::toString(self.SD_CLUSTERS_PER_TILE),
            double::toString(self.MEAN_PCT_PF_CLUSTERS_PER_TILE),
            double::toString(self.SD_PCT_PF_CLUSTERS_PER_TILE),
            double::toString(self.MEAN_PF_CLUSTERS_PER_TILE),
            double::toString(self.SD_PF_CLUSTERS_PER_TILE),
        )
    }
}

impl MetricBean for IlluminaBasecallingMetrics {
    const CLASS: &'static str = "picard.illumina.IlluminaBasecallingMetrics";
    metric_fields!(
        LANE,
        MOLECULAR_BARCODE_SEQUENCE_1,
        MOLECULAR_BARCODE_NAME,
        TOTAL_BASES,
        PF_BASES,
        TOTAL_READS,
        PF_READS,
        TOTAL_CLUSTERS,
        PF_CLUSTERS,
        MEAN_CLUSTERS_PER_TILE,
        SD_CLUSTERS_PER_TILE,
        MEAN_PCT_PF_CLUSTERS_PER_TILE,
        SD_PCT_PF_CLUSTERS_PER_TILE,
        MEAN_PF_CLUSTERS_PER_TILE,
        SD_PF_CLUSTERS_PER_TILE,
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn null_empty_and_numeric_text_follow_the_original_template() {
        let row = IlluminaBasecallingMetrics {
            MOLECULAR_BARCODE_SEQUENCE_1: Some(String::new()),
            MOLECULAR_BARCODE_NAME: Some("α%".into()),
            TOTAL_READS: 17,
            MEAN_CLUSTERS_PER_TILE: -0.0,
            SD_CLUSTERS_PER_TILE: 1.0e23,
            MEAN_PCT_PF_CLUSTERS_PER_TILE: f64::from_bits(1),
            SD_PCT_PF_CLUSTERS_PER_TILE: f64::NAN,
            MEAN_PF_CLUSTERS_PER_TILE: f64::INFINITY,
            SD_PF_CLUSTERS_PER_TILE: f64::NEG_INFINITY,
            ..Default::default()
        };
        assert_eq!(
            row.toString(),
            concat!(
                "IlluminaBasecallingMetric(Lane:null,Barcode:,Name:α%,",
                "MEAN_CLUSTERS_PER_TILE:-0.0,SD_CLUSTERS_PER_TILE:9.999999999999999E22,",
                "MEAN_PCT_PF_CLUSTERS_PER_TILE:4.9E-324,SD_PCT_PF_CLUSTERS_STD_PER_TILE:NaN,",
                "MEAN_PF_CLUSTERS_PER_TILE:Infinity,SD_PF_CLUSTERS_PER_TILE:-Infinity"
            )
        );
    }

    #[test]
    fn all_columns_and_default_values_survive_typed_conversion() {
        let row = IlluminaBasecallingMetrics::new();
        let copy = IlluminaBasecallingMetrics::from_metric_base(&row.to_metric_base()).unwrap();
        assert_eq!(IlluminaBasecallingMetrics::FIELD_NAMES.len(), 15);
        assert_eq!(copy.toString(), row.toString());
        assert_eq!(copy.TOTAL_BASES, 0);
        assert_eq!(copy.SD_PCT_PF_CLUSTERS_PER_TILE.to_bits(), 0);
        assert!(copy.MOLECULAR_BARCODE_NAME.is_none());
    }
}
