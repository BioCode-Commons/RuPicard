//! Port of `picard/illumina/parser/ClusterData.java` (owner: T33A).

use super::{read_data::ReadData, read_type::ReadType};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::cell::RefCell;
use std::rc::Rc;

pub type SharedRead = Rc<RefCell<ReadData>>;
pub type SharedReads = Rc<RefCell<Vec<Option<SharedRead>>>>;

#[derive(Debug)]
pub struct ClusterData {
    lane: i32,
    tile: i32,
    x: i32,
    y: i32,
    reads: Option<SharedReads>,
    pf: Option<bool>,
    matched_barcode: Option<String>,
}

fn exception(class: &'static str, message: impl Into<String>) -> JavaException {
    let message: String = message.into();
    JavaException {
        class,
        message: Some(message.into()),
    }
}

impl ClusterData {
    /// Retain the caller's array as well as the individual read objects.
    pub fn from_reads(reads: Option<SharedReads>) -> Self {
        Self {
            lane: -1,
            tile: -1,
            x: -1,
            y: -1,
            reads,
            pf: None,
            matched_barcode: None,
        }
    }

    pub fn try_from_types(read_types: Option<&[Option<ReadType>]>) -> JResult<Self> {
        let types = read_types.ok_or_else(|| {
            exception(
                "java.lang.NullPointerException",
                "Cannot read the array length because \"readTypes\" is null",
            )
        })?;
        Ok(Self::from_types(types))
    }

    /// Each entry creates a distinct read, even for a null read type.
    pub fn from_types(read_types: &[Option<ReadType>]) -> Self {
        let reads = read_types
            .iter()
            .map(|&ty| Some(Rc::new(RefCell::new(ReadData::with_type(ty)))))
            .collect();
        Self::from_reads(Some(Rc::new(RefCell::new(reads))))
    }

    pub fn to_string_java(&self) -> String {
        let pf = match self.pf {
            Some(true) => "true",
            Some(false) => "false",
            None => "null",
        };
        format!(
            "ClusterData(lane: {}; tile: {}; x: {}; y: {}; pf: {}; matchedBarcode: {})",
            self.lane,
            self.tile,
            self.x,
            self.y,
            pf,
            self.matched_barcode.as_deref().unwrap_or("null")
        )
    }

    pub fn get_tile(&self) -> i32 {
        self.tile
    }

    pub fn set_tile(&mut self, tile: i32) {
        self.tile = tile;
    }

    pub fn tile_is_set(&self) -> bool {
        self.tile != -1
    }

    pub fn get_read(&self, index: i32) -> JResult<Option<SharedRead>> {
        let reads = self
            .reads
            .as_ref()
            .ok_or_else(|| {
                exception(
                    "java.lang.NullPointerException",
                    "Cannot load from object array because \"this.reads\" is null",
                )
            })?
            .borrow();
        usize::try_from(index)
            .ok()
            .and_then(|i| reads.get(i))
            .cloned()
            .ok_or_else(|| {
                exception(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!("Index {index} out of bounds for length {}", reads.len()),
                )
            })
    }

    pub fn get_num_reads(&self) -> JResult<i32> {
        self.reads
            .as_ref()
            .map(|reads| reads.borrow().len() as i32)
            .ok_or_else(|| {
                exception(
                    "java.lang.NullPointerException",
                    "Cannot read the array length because \"this.reads\" is null",
                )
            })
    }

    fn mismatch(&self, field: &str, current: i32, supplied: i32) -> JavaException {
        exception(
            "picard.PicardException",
            format!(
                "{field} mismatch for {} : {current} != {supplied}",
                self.to_string_java()
            ),
        )
    }

    pub fn set_or_check_tile(&mut self, tile: i32) -> JResult<()> {
        if !self.tile_is_set() {
            self.tile = tile;
        } else if self.tile != tile {
            return Err(self.mismatch("Tile number", self.tile, tile));
        }
        Ok(())
    }

    pub fn get_lane(&self) -> i32 {
        self.lane
    }

    pub fn set_lane(&mut self, lane: i32) {
        self.lane = lane;
    }

    pub fn lane_is_set(&self) -> bool {
        self.lane != -1
    }

    pub fn set_or_check_lane(&mut self, lane: i32) -> JResult<()> {
        if !self.lane_is_set() {
            self.lane = lane;
        } else if self.lane != lane {
            return Err(self.mismatch("Lane number", self.lane, lane));
        }
        Ok(())
    }

    pub fn get_x(&self) -> i32 {
        self.x
    }

    pub fn set_x(&mut self, x: i32) {
        self.x = x;
    }

    pub fn x_is_set(&self) -> bool {
        self.x != -1
    }

    pub fn set_or_check_x(&mut self, x: i32) -> JResult<()> {
        if !self.x_is_set() {
            self.x = x;
        } else if self.x != x {
            return Err(self.mismatch("X value", self.x, x));
        }
        Ok(())
    }

    pub fn get_y(&self) -> i32 {
        self.y
    }

    pub fn set_y(&mut self, y: i32) {
        self.y = y;
    }

    pub fn y_is_set(&self) -> bool {
        self.y != -1
    }

    pub fn set_or_check_y(&mut self, y: i32) -> JResult<()> {
        if !self.y_is_set() {
            self.y = y;
        } else if self.y != y {
            return Err(self.mismatch("Y value", self.y, y));
        }
        Ok(())
    }

    pub fn is_pf(&self) -> Option<bool> {
        self.pf
    }

    pub fn set_pf(&mut self, pf: bool) {
        self.pf = Some(pf);
    }

    pub fn set_or_check_pf(&mut self, pf: bool) -> JResult<()> {
        match self.pf {
            None => self.pf = Some(pf),
            Some(old) if old != pf => {
                return Err(exception(
                    "picard.PicardException",
                    format!("PF value mismatch for {} : ", self.to_string_java()),
                ));
            }
            Some(_) => {}
        }
        Ok(())
    }

    pub fn get_matched_barcode(&self) -> Option<&str> {
        self.matched_barcode.as_deref()
    }

    pub fn set_matched_barcode(&mut self, matched_barcode: Option<String>) {
        self.matched_barcode = matched_barcode;
    }
}
