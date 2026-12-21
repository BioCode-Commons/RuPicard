//! Port of `picard/illumina/parser/CbclData.java` (owner: T33A).

use super::bcl_data::BclData;
use super::illumina_data::{
    BaseData, IlluminaData, PfData, PositionalData, QualityData, SharedRows,
};
use super::readers::abstract_illumina_position_file_reader::{
    JResult, JavaException, PositionInfo,
};
use std::ops::Deref;
use std::rc::Rc;

#[derive(Debug)]
pub struct CbclData {
    bcl: BclData,
    tile: i32,
    position_info: Option<Rc<PositionInfo>>,
}

impl CbclData {
    pub fn new(output_lengths: Option<&[i32]>, tile: i32) -> JResult<Self> {
        Ok(Self {
            bcl: BclData::new(output_lengths)?,
            tile,
            position_info: None,
        })
    }

    pub fn get_tile(&self) -> i32 {
        self.tile
    }

    pub fn get_position_info(&self) -> Option<Rc<PositionInfo>> {
        self.position_info.clone()
    }

    pub fn set_position_info(&mut self, position_info: Option<Rc<PositionInfo>>) {
        self.position_info = position_info;
    }
}

impl Deref for CbclData {
    type Target = BclData;

    fn deref(&self) -> &Self::Target {
        &self.bcl
    }
}

impl IlluminaData for CbclData {}

impl BaseData for CbclData {
    fn get_bases(&self) -> SharedRows {
        self.bcl.get_bases()
    }
}

impl QualityData for CbclData {
    fn get_qualities(&self) -> SharedRows {
        self.bcl.get_qualities()
    }
}

impl PfData for CbclData {
    fn is_pf(&self) -> bool {
        true
    }
}

fn missing_position(field: &str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(
            format!("Cannot read field \"{field}\" because \"this.positionInfo\" is null").into(),
        ),
    }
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
