//! Port of `picard/illumina/parser/CbclData.java` (owner: T33A).

use super::bcl_data::BclData;
use super::illumina_data::{BaseData, IlluminaData, PfData, PositionalData, QualityData};
use super::readers::abstract_illumina_position_file_reader::{
    JResult, JavaException, PositionInfo,
};
use crate::helpers::exceptions;

#[derive(Debug)]
pub struct CbclData {
    bcl: BclData,
    tile: i32,
    position_info: Option<PositionInfo>,
}

impl CbclData {
    pub fn new(bcl: BclData, tile: i32) -> Self {
        Self {
            bcl,
            tile,
            position_info: None,
        }
    }

    pub fn get_tile(&self) -> i32 {
        self.tile
    }

    pub fn get_position_info(&self) -> Option<&PositionInfo> {
        self.position_info.as_ref()
    }

    pub fn set_position_info(&mut self, position_info: Option<PositionInfo>) {
        self.position_info = position_info;
    }
}

impl IlluminaData for CbclData {}

impl BaseData for CbclData {
    fn get_bases(&mut self, read: usize) -> Option<Vec<u8>> {
        self.bcl.get_bases(read)
    }
}

impl QualityData for CbclData {
    fn get_qualities(&mut self, read: usize) -> Option<Vec<u8>> {
        self.bcl.get_qualities(read)
    }
}

impl PfData for CbclData {
    fn is_pf(&self) -> bool {
        true
    }
}

fn missing_position(field: &str) -> JavaException {
    exceptions::error(
        "java.lang.NullPointerException",
        format!("Cannot read field \"{field}\" because \"this.positionInfo\" is null"),
    )
}

impl PositionalData for CbclData {
    fn get_x_coordinate(&self) -> JResult<i32> {
        self.position_info
            .as_ref()
            .map(|p| p.x_qseq_coord)
            .ok_or_else(|| missing_position("xQseqCoord"))
    }

    fn get_y_coordinate(&self) -> JResult<i32> {
        self.position_info
            .as_ref()
            .map(|p| p.y_qseq_coord)
            .ok_or_else(|| missing_position("yQseqCoord"))
    }
}
