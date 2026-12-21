//! Port of `picard/illumina/parser/Tile.java` (owner: T33A).
// Copyright (c) 2014 The Broad Institute. See licenses/picard-LICENSE.txt.

use super::{tile_phasing_value::TilePhasingValue, tile_template_read::TileTemplateRead};
use ruhtsjdk::htsjdk::samtools::util::CollectionUtil;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::collections::BTreeMap;

#[derive(Clone, Debug)]
pub struct Tile {
    lane: i32,
    tile: i32,
    density: f32,
    clusters: f32,
    phasing_map: BTreeMap<TileTemplateRead, f32>,
    pre_phasing_map: BTreeMap<TileTemplateRead, f32>,
}

fn null_pointer() -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: None,
    }
}

impl Tile {
    pub fn new(
        lane: i32,
        tile: i32,
        density: f32,
        clusters: f32,
        tile_phasing_values: Option<&[Option<TilePhasingValue>]>,
    ) -> JResult<Self> {
        let values = Self::ensure_sole_tile_phasing_values_per_read(
            tile_phasing_values.ok_or_else(null_pointer)?,
        )?;
        let mut phasing_map = BTreeMap::new();
        let mut pre_phasing_map = BTreeMap::new();
        for (read, value) in TileTemplateRead::VALUES.into_iter().zip(values) {
            if let Some(value) = value {
                phasing_map.insert(read, value.get_phasing_value());
                pre_phasing_map.insert(read, value.get_pre_phasing_value());
            }
        }
        Ok(Self {
            lane,
            tile,
            density,
            clusters,
            phasing_map,
            pre_phasing_map,
        })
    }

    pub fn get_lane_number(&self) -> i32 {
        self.lane
    }

    pub fn get_tile_number(&self) -> i32 {
        self.tile
    }

    pub fn get_cluster_density(&self) -> f32 {
        self.density
    }

    pub fn get_cluster_count(&self) -> f32 {
        self.clusters
    }

    pub fn get_phasing_map(&self) -> &BTreeMap<TileTemplateRead, f32> {
        &self.phasing_map
    }

    pub fn get_pre_phasing_map(&self) -> &BTreeMap<TileTemplateRead, f32> {
        &self.pre_phasing_map
    }

    fn ensure_sole_tile_phasing_values_per_read(
        values: &[Option<TilePhasingValue>],
    ) -> JResult<[Option<TilePhasingValue>; 2]> {
        let mut groups = [None; 2];
        let mut counts = [0_usize; 2];
        // groupingBy checks every element and key before any uniqueness checks.
        for &value in values {
            let value = value.ok_or_else(null_pointer)?;
            let read = value
                .get_tile_template_read()
                .ok_or_else(|| JavaException {
                    class: "java.lang.NullPointerException",
                    message: Some("element cannot be mapped to a null key".into()),
                })?;
            let index = read.ordinal() as usize;
            counts[index] += 1;
            groups[index] = Some(value);
        }
        for count in counts {
            if count > 1 {
                // Only the class names are stable in Java's object rendering.
                let names = std::iter::repeat_n("picard.illumina.parser.TilePhasingValue", count);
                CollectionUtil::getSoleElement(names).map_err(|message| JavaException {
                    class: "java.lang.IllegalArgumentException",
                    message: Some(message.into()),
                })?;
            }
        }
        Ok(groups)
    }
}
