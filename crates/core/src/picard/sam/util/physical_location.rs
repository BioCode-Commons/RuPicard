//! Port of `picard/sam/util/PhysicalLocation.java` (owner: U-SAMUTIL).

use rupicard_jdk::java::lang::throwable::JResult;
use std::ops::DerefMut;

pub const NO_VALUE: i32 = -1;

/// Access to cluster coordinates. Some locations carry only a tile and coordinates.
#[allow(non_snake_case)]
pub trait PhysicalLocation {
    fn getReadGroup(&self) -> JResult<i16>;
    fn setReadGroup(&mut self, read_group: i16) -> JResult<()>;
    fn getTile(&self) -> i16;
    fn setTile(&mut self, tile: i16);
    fn getX(&self) -> i32;
    fn setX(&mut self, x: i32);
    fn getY(&self) -> i32;
    fn setY(&mut self, y: i32);
    fn getLibraryId(&self) -> JResult<i16>;
    fn setLibraryId(&mut self, library_id: i16) -> JResult<()>;

    fn hasLocation(&self) -> bool {
        i32::from(self.getTile()) != NO_VALUE
    }
}

/// Opt in when a derived record inherits every location method unchanged.
pub trait DelegatesLocation: DerefMut<Target: PhysicalLocation> {}

#[allow(non_snake_case)]
impl<T: DelegatesLocation> PhysicalLocation for T {
    fn getReadGroup(&self) -> JResult<i16> {
        self.deref().getReadGroup()
    }

    fn setReadGroup(&mut self, read_group: i16) -> JResult<()> {
        self.deref_mut().setReadGroup(read_group)
    }

    fn getTile(&self) -> i16 {
        self.deref().getTile()
    }

    fn setTile(&mut self, tile: i16) {
        self.deref_mut().setTile(tile);
    }

    fn getX(&self) -> i32 {
        self.deref().getX()
    }

    fn setX(&mut self, x: i32) {
        self.deref_mut().setX(x);
    }

    fn getY(&self) -> i32 {
        self.deref().getY()
    }

    fn setY(&mut self, y: i32) {
        self.deref_mut().setY(y);
    }

    fn getLibraryId(&self) -> JResult<i16> {
        self.deref().getLibraryId()
    }

    fn setLibraryId(&mut self, library_id: i16) -> JResult<()> {
        self.deref_mut().setLibraryId(library_id)
    }

    fn hasLocation(&self) -> bool {
        self.deref().hasLocation()
    }
}
