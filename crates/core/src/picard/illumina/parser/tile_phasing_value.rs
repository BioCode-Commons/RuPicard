//! Port of `picard/illumina/parser/TilePhasingValue.java` (owner: T33A).

use super::tile_template_read::TileTemplateRead;

/// The template key can be null here. Tile checks it when grouping reads.
#[derive(Clone, Copy, Debug)]
pub struct TilePhasingValue {
    tile_template_read: Option<TileTemplateRead>,
    phasing_value: f32,
    pre_phasing_value: f32,
}

impl TilePhasingValue {
    pub fn new(
        tile_template_read: Option<TileTemplateRead>,
        phasing_value: f32,
        pre_phasing_value: f32,
    ) -> Self {
        Self {
            tile_template_read,
            phasing_value,
            pre_phasing_value,
        }
    }

    pub fn get_tile_template_read(&self) -> Option<TileTemplateRead> {
        self.tile_template_read
    }

    pub fn get_phasing_value(&self) -> f32 {
        self.phasing_value
    }

    pub fn get_pre_phasing_value(&self) -> f32 {
        self.pre_phasing_value
    }
}
