//! Port of `picard/sam/util/PhysicalLocationShort.java` (owner: U-SAMUTIL).

use super::{physical_location::PhysicalLocation, physical_location_int::PhysicalLocationInt};
use rupicard_jdk::java::lang::throwable::JResult;
use std::ops::{Deref, DerefMut};

/// The Java fields are still int. Only writes through setX and setY narrow to short.
#[derive(Clone, Copy, Debug, Default)]
pub struct PhysicalLocationShort {
    pub location: PhysicalLocationInt,
}

impl Deref for PhysicalLocationShort {
    type Target = PhysicalLocationInt;

    fn deref(&self) -> &Self::Target {
        &self.location
    }
}

impl DerefMut for PhysicalLocationShort {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.location
    }
}

#[allow(non_snake_case)]
impl PhysicalLocation for PhysicalLocationShort {
    fn getReadGroup(&self) -> JResult<i16> {
        self.location.getReadGroup()
    }

    fn setReadGroup(&mut self, read_group: i16) -> JResult<()> {
        self.location.setReadGroup(read_group)
    }

    fn getTile(&self) -> i16 {
        self.location.getTile()
    }

    fn setTile(&mut self, tile: i16) {
        self.location.setTile(tile);
    }

    fn getX(&self) -> i32 {
        self.location.getX()
    }

    fn setX(&mut self, x: i32) {
        self.location.setX(i32::from(x as i16));
    }

    fn getY(&self) -> i32 {
        self.location.getY()
    }

    fn setY(&mut self, y: i32) {
        self.location.setY(i32::from(y as i16));
    }

    fn getLibraryId(&self) -> JResult<i16> {
        self.location.getLibraryId()
    }

    fn setLibraryId(&mut self, library_id: i16) -> JResult<()> {
        self.location.setLibraryId(library_id)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn signed_narrowing_only_in_setters() {
        let mut short = PhysicalLocationShort::default();
        assert_eq!((short.tile, short.x, short.y), (-1, -1, -1));
        short.x = 65_536;
        assert_eq!(short.getX(), 65_536);
        let loc: &mut dyn PhysicalLocation = &mut short;
        loc.setX(32_768);
        loc.setY(-32_769);
        assert_eq!((loc.getX(), loc.getY()), (-32_768, 32_767));
        assert!(!loc.hasLocation());
        loc.setTile(0);
        assert!(loc.hasLocation());
        for err in [
            loc.getReadGroup().unwrap_err(),
            loc.setReadGroup(0).unwrap_err(),
            loc.getLibraryId().unwrap_err(),
            loc.setLibraryId(0).unwrap_err(),
        ] {
            assert_eq!(err.to_string(), "picard.PicardException: Not Implemented");
        }
    }
}
