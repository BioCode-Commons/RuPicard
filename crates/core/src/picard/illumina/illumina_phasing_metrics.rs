//! Port of `picard/illumina/IlluminaPhasingMetrics.java` (owner: T33B).
// Copyright (c) 2014 The Broad Institute. See licenses/picard-LICENSE.txt.

use super::{lane_phasing_metrics_collector::LanePhasingMetricsCollector, parser::tile::Tile};
use crate::picard::metrics::multilevel_metrics::{MetricBean, metric_fields};
use rupicard_jdk::java::lang::throwable::JResult;

#[allow(non_snake_case)]
#[derive(Debug, Clone, Default)]
pub struct IlluminaPhasingMetrics {
    pub LANE: i64,
    pub TYPE_NAME: Option<String>,
    pub PHASING_APPLIED: f64,
    pub PREPHASING_APPLIED: f64,
}

#[allow(non_snake_case)]
impl IlluminaPhasingMetrics {
    pub fn getPhasingMetricsForTiles(
        lane: i64,
        tiles_for_lane: Option<&[Option<Tile>]>,
        use_percentage: bool,
    ) -> JResult<Vec<Self>> {
        let collector = LanePhasingMetricsCollector::new(tiles_for_lane, use_percentage)?;
        Ok(collector
            .getMedianPhasingMap()
            .iter()
            .map(|(&read, &value)| Self {
                LANE: lane,
                TYPE_NAME: Some(read.name().into()),
                PHASING_APPLIED: f64::from(value),
                PREPHASING_APPLIED: f64::from(collector.getMedianPrePhasingMap()[&read]),
            })
            .collect())
    }

    pub fn getExtension() -> &'static str {
        "illumina_phasing_metrics"
    }
}

impl MetricBean for IlluminaPhasingMetrics {
    const CLASS: &'static str = "picard.illumina.IlluminaPhasingMetrics";
    metric_fields!(LANE, TYPE_NAME, PHASING_APPLIED, PREPHASING_APPLIED);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::picard::illumina::parser::{
        tile_phasing_value::TilePhasingValue, tile_template_read::TileTemplateRead,
    };

    #[test]
    fn uses_supplied_lane_and_orders_sparse_reads() {
        let tiles = [
            TileTemplateRead::SECOND,
            TileTemplateRead::FIRST,
            TileTemplateRead::SECOND,
        ]
        .map(|r| {
            let v = if r == TileTemplateRead::FIRST {
                0.25
            } else {
                0.5
            };
            let vals = [Some(TilePhasingValue::new(Some(r), v, v + 0.125))];
            Some(Tile::new(7, 9, 0.0, 0.0, Some(&vals)).unwrap())
        });
        let rows = IlluminaPhasingMetrics::getPhasingMetricsForTiles(i64::MAX, Some(&tiles), true)
            .unwrap();
        assert_eq!(rows.len(), 2);
        assert_eq!(rows[0].TYPE_NAME.as_deref(), Some("FIRST"));
        assert_eq!(rows[1].TYPE_NAME.as_deref(), Some("SECOND"));
        assert_eq!(rows[0].LANE, i64::MAX);
        assert_eq!(rows[1].PHASING_APPLIED, 50.0);
        assert_eq!(rows[0].PREPHASING_APPLIED, 37.5);
    }

    #[test]
    fn metric_fields_and_defaults() {
        let row = IlluminaPhasingMetrics::default();
        let copy = IlluminaPhasingMetrics::from_metric_base(&row.to_metric_base()).unwrap();
        assert_eq!(copy.TYPE_NAME, None);
        assert_eq!(copy.LANE, 0);
        assert_eq!(
            IlluminaPhasingMetrics::FIELD_NAMES,
            ["LANE", "TYPE_NAME", "PHASING_APPLIED", "PREPHASING_APPLIED"]
        );
        assert_eq!(
            IlluminaPhasingMetrics::getExtension(),
            "illumina_phasing_metrics"
        );
    }
}
