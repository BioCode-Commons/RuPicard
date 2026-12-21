//! Port of `picard/sam/util/PhysicalLocationInt.java` (owner: U-SAMUTIL).

use super::physical_location::{NO_VALUE, PhysicalLocation};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};

#[derive(Clone, Copy, Debug)]
pub struct PhysicalLocationInt {
    pub tile: i16,
    pub x: i32,
    pub y: i32,
}

impl Default for PhysicalLocationInt {
    fn default() -> Self {
        Self {
            tile: NO_VALUE as i16,
            x: NO_VALUE,
            y: NO_VALUE,
        }
    }
}

fn not_implemented() -> JavaException {
    JavaException {
        class: "picard.PicardException",
        message: Some("Not Implemented".into()),
    }
}

#[allow(non_snake_case)]
impl PhysicalLocation for PhysicalLocationInt {
    fn getReadGroup(&self) -> JResult<i16> {
        Err(not_implemented())
    }

    fn setReadGroup(&mut self, _read_group: i16) -> JResult<()> {
        Err(not_implemented())
    }

    fn getTile(&self) -> i16 {
        self.tile
    }

    fn setTile(&mut self, tile: i16) {
        self.tile = tile;
    }

    fn getX(&self) -> i32 {
        self.x
    }

    fn setX(&mut self, x: i32) {
        self.x = x;
    }

    fn getY(&self) -> i32 {
        self.y
    }

    fn setY(&mut self, y: i32) {
        self.y = y;
    }

    fn getLibraryId(&self) -> JResult<i16> {
        Err(not_implemented())
    }

    fn setLibraryId(&mut self, _library_id: i16) -> JResult<()> {
        Err(not_implemented())
    }
}
