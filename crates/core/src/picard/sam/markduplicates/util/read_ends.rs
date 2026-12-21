//! Port of `picard/sam/markduplicates/util/ReadEnds.java` (owner: T15).

use crate::picard::sam::util::{
    physical_location::PhysicalLocation, physical_location_int::PhysicalLocationInt,
};
use rupicard_jdk::java::lang::throwable::JResult;
use std::ops::{Deref, DerefMut};

/// Common fields of the duplicate marking records.
#[derive(Clone, Copy, Debug)]
pub struct ReadEnds {
    pub location: PhysicalLocationInt,
    pub library_id: i16,
    pub orientation: i8,
    pub read1_reference_index: i32,
    pub read1_coordinate: i32,
    pub read2_reference_index: i32,
    /// For unpaired flow reads this can be the end coordinate of read one.
    pub read2_coordinate: i32,
    pub read_group: i16,
    pub orientation_for_optical_duplicates: i8,
    pub is_optical_duplicate: bool,
}

impl Default for ReadEnds {
    fn default() -> Self {
        Self {
            location: PhysicalLocationInt::default(),
            library_id: 0,
            orientation: Self::F,
            read1_reference_index: -1,
            read1_coordinate: -1,
            read2_reference_index: -1,
            read2_coordinate: -1,
            read_group: -1,
            orientation_for_optical_duplicates: -1,
            is_optical_duplicate: false,
        }
    }
}

impl Deref for ReadEnds {
    type Target = PhysicalLocationInt;

    fn deref(&self) -> &Self::Target {
        &self.location
    }
}

impl DerefMut for ReadEnds {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.location
    }
}

#[allow(non_snake_case)]
impl ReadEnds {
    pub const F: i8 = 0;
    pub const R: i8 = 1;
    pub const FF: i8 = 2;
    pub const FR: i8 = 3;
    pub const RR: i8 = 4;
    pub const RF: i8 = 5;

    pub fn isPaired(&self) -> bool {
        self.read2_reference_index != -1
    }

    pub fn getOrientationByte(read1_negative_strand: bool, read2_negative_strand: bool) -> i8 {
        match (read1_negative_strand, read2_negative_strand) {
            (false, false) => Self::FF,
            (false, true) => Self::FR,
            (true, true) => Self::RR,
            (true, false) => Self::RF,
        }
    }
}

#[allow(non_snake_case)]
impl PhysicalLocation for ReadEnds {
    fn getReadGroup(&self) -> JResult<i16> {
        Ok(self.read_group)
    }

    fn setReadGroup(&mut self, read_group: i16) -> JResult<()> {
        self.read_group = read_group;
        Ok(())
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
        self.location.setX(x);
    }

    fn getY(&self) -> i32 {
        self.location.getY()
    }

    fn setY(&mut self, y: i32) {
        self.location.setY(y);
    }

    fn getLibraryId(&self) -> JResult<i16> {
        Ok(self.library_id)
    }

    fn setLibraryId(&mut self, library_id: i16) -> JResult<()> {
        self.library_id = library_id;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pairing_and_location_use_independent_sentinels() {
        let mut ends = ReadEnds {
            read2_coordinate: 100,
            ..ReadEnds::default()
        };
        assert!(!ends.isPaired());
        ends.read2_reference_index = -2;
        assert!(ends.isPaired());
        let loc: &mut dyn PhysicalLocation = &mut ends;
        assert!(!loc.hasLocation());
        assert_eq!(loc.getReadGroup(), Ok(-1));
        assert_eq!(loc.getLibraryId(), Ok(0));
        loc.setTile(-2);
        loc.setX(i32::MAX);
        loc.setY(i32::MIN);
        loc.setReadGroup(i16::MIN).unwrap();
        loc.setLibraryId(i16::MAX).unwrap();
        assert!(loc.hasLocation());
        assert_eq!((ends.x, ends.y), (i32::MAX, i32::MIN));
        assert_eq!((ends.read_group, ends.library_id), (i16::MIN, i16::MAX));
    }
}
