//! Port of `picard/illumina/LanePhasingMetricsCollector.java` (owner: T33B).
// Copyright (c) 2014 The Broad Institute. See licenses/picard-LICENSE.txt.

use super::parser::{tile::Tile, tile_template_read::TileTemplateRead};
use crate::picard::util::math_util;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::collections::BTreeMap;

fn null(message: &'static str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(message.into()),
    }
}

#[derive(Debug)]
pub struct LanePhasingMetricsCollector {
    median_phasing_map: BTreeMap<TileTemplateRead, f32>,
    median_pre_phasing_map: BTreeMap<TileTemplateRead, f32>,
}

#[allow(non_snake_case)]
impl LanePhasingMetricsCollector {
    pub fn new(lane_tiles: Option<&[Option<Tile>]>, use_percentage: bool) -> JResult<Self> {
        let tiles = lane_tiles.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.Collection.iterator()" because "laneTiles" is null"#)
        })?;
        let mut phasing = TileTemplateRead::VALUES.map(|_| Vec::new());
        let mut pre_phasing = TileTemplateRead::VALUES.map(|_| Vec::new());
        for tile in tiles {
            let tile = tile.as_ref().ok_or_else(|| {
                null(r#"Cannot invoke "picard.illumina.parser.Tile.getPhasingMap()" because "tile" is null"#)
            })?;
            for (&read, &value) in tile.get_phasing_map() {
                let i = read.ordinal() as usize;
                phasing[i].push(Some(value));
                pre_phasing[i].push(tile.get_pre_phasing_map().get(&read).copied());
            }
        }

        // TreeMap orders keys by the template enum's declaration order.
        let mut median_phasing_map = BTreeMap::new();
        let mut median_pre_phasing_map = BTreeMap::new();
        for read in TileTemplateRead::VALUES {
            let i = read.ordinal() as usize;
            if !phasing[i].is_empty() {
                median_phasing_map.insert(read, Self::median(Some(&phasing[i]), use_percentage)?);
                median_pre_phasing_map
                    .insert(read, Self::median(Some(&pre_phasing[i]), use_percentage)?);
            }
        }
        Ok(Self {
            median_phasing_map,
            median_pre_phasing_map,
        })
    }

    pub fn getMedianPhasingMap(&self) -> &BTreeMap<TileTemplateRead, f32> {
        &self.median_phasing_map
    }

    pub fn getMedianPrePhasingMap(&self) -> &BTreeMap<TileTemplateRead, f32> {
        &self.median_pre_phasing_map
    }

    /// Exposed for direct checks against the private Java method.
    #[doc(hidden)]
    pub fn median(phase_values: Option<&[Option<f32>]>, use_percentage: bool) -> JResult<f32> {
        let phase_values = phase_values.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.Collection.size()" because "phaseValues" is null"#)
        })?;
        let mut values = Vec::with_capacity(phase_values.len());
        for value in phase_values {
            let v = value.ok_or_else(|| {
                null(r#"Cannot invoke "java.lang.Float.floatValue()" because "phaseValue" is null"#)
            })?;
            values.push(f64::from(v));
        }
        // The original narrows the double median before scaling in single precision.
        let median = math_util::median(values.as_slice())? as f32;
        Ok(if use_percentage {
            median * 100.0
        } else {
            median
        })
    }
}

#[cfg(test)]
mod tests {
    use super::LanePhasingMetricsCollector as Collector;

    #[test]
    fn median_rounds_before_scaling() {
        let values = [Some(1.0), Some(f32::from_bits(0x3f800001))];
        assert_eq!(Collector::median(Some(&values), true).unwrap(), 100.0);
        assert_eq!(
            Collector::median(Some(&[Some(-0.0)]), true)
                .unwrap()
                .to_bits(),
            0x80000000
        );
    }

    #[test]
    fn empty_collection_and_empty_median_are_different() {
        let collector = Collector::new(Some(&[]), false).unwrap();
        assert!(collector.getMedianPhasingMap().is_empty());
        assert!(collector.getMedianPrePhasingMap().is_empty());
        assert_eq!(
            Collector::median(Some(&[]), false).unwrap_err().class,
            "java.lang.IllegalArgumentException"
        );
        assert_eq!(
            Collector::median(Some(&[None]), false).unwrap_err().class,
            "java.lang.NullPointerException"
        );
    }
}
