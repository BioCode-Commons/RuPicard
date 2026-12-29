//! Port of `picard/sam/markduplicates/util/PhysicalLocationForMateCigar.java` (owner: T17).

use crate::helpers::exceptions;
use crate::picard::sam::util::{
    physical_location::PhysicalLocation, physical_location_int::PhysicalLocationInt,
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::any::Any;
use std::hash::{Hash, Hasher};

/// A snapshot of the five coordinates used by the mate-cigar location set.
/// The record's other fields and its identity have no part in equality.
#[derive(Debug, Clone, Copy)]
pub struct PhysicalLocationForMateCigar {
    location: PhysicalLocationInt,
    read_group: i16,
    library_id: i16,
}

#[allow(non_snake_case)]
impl PhysicalLocationForMateCigar {
    pub fn new<T: PhysicalLocation + ?Sized>(rec: &T) -> JResult<Self> {
        let read_group = rec.getReadGroup()?;
        let location = PhysicalLocationInt {
            tile: rec.getTile(),
            x: rec.getX(),
            y: rec.getY(),
        };
        let library_id = rec.getLibraryId()?;
        Ok(Self {
            location,
            read_group,
            library_id,
        })
    }

    pub fn new_nullable<T: PhysicalLocation + ?Sized>(rec: Option<&T>) -> JResult<Self> {
        Self::new(rec.ok_or_else(Self::null_record)?)
    }

    pub(super) fn null_record() -> JavaException {
        exceptions::error(
            "java.lang.NullPointerException",
            "Cannot invoke \"picard.sam.util.PhysicalLocation.getReadGroup()\" because \"rec\" is null",
        )
    }

    fn fields(&self) -> (i16, i16, i16, i32, i32) {
        (
            self.library_id,
            self.read_group,
            self.getTile(),
            self.getY(),
            self.getX(),
        )
    }

    pub fn equals(&self, other: Option<&dyn Any>) -> bool {
        other.and_then(|obj| obj.downcast_ref::<Self>()) == Some(self)
    }

    pub fn hashCode(&self) -> i32 {
        let (library, group, tile, y, x) = self.fields();
        [i32::from(group), i32::from(tile), y, x]
            .into_iter()
            .fold(i32::from(library), |h, v| {
                h.wrapping_mul(31).wrapping_add(v)
            })
    }
}

impl PartialEq for PhysicalLocationForMateCigar {
    fn eq(&self, other: &Self) -> bool {
        self.fields() == other.fields()
    }
}

impl Eq for PhysicalLocationForMateCigar {}

impl Hash for PhysicalLocationForMateCigar {
    fn hash<H: Hasher>(&self, state: &mut H) {
        // The private set can use all five values, even when hashCode collides.
        self.fields().hash(state);
    }
}

#[allow(non_snake_case)]
impl PhysicalLocation for PhysicalLocationForMateCigar {
    fn getReadGroup(&self) -> JResult<i16> {
        Ok(self.read_group)
    }

    fn setReadGroup(&mut self, group: i16) -> JResult<()> {
        self.read_group = group;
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

    fn setLibraryId(&mut self, id: i16) -> JResult<()> {
        self.library_id = id;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::super::read_ends::ReadEnds;
    use super::*;

    #[test]
    fn snapshots_do_not_alias_records_or_compare_equal_to_them() {
        let mut record = ReadEnds::default();
        let a = PhysicalLocationForMateCigar::new(&record).unwrap();
        record.setX(50);
        assert_eq!(a.getX(), -1);
        assert!(a.equals(Some(&a)));
        assert!(!a.equals(Some(&record)));
        assert!(!a.equals(None));
        assert_eq!(
            PhysicalLocationForMateCigar::new(&record.location)
                .unwrap_err()
                .class,
            "picard.PicardException"
        );
    }

    #[test]
    fn hash_uses_y_before_x_and_wraps() {
        let mut a = PhysicalLocationForMateCigar::new(&ReadEnds::default()).unwrap();
        a.setLibraryId(0).unwrap();
        a.setReadGroup(0).unwrap();
        a.setTile(0);
        a.setY(i32::MAX);
        a.setX(31);
        assert_eq!(a.hashCode(), i32::MIN);
        let mut b = a;
        b.setY(i32::MIN);
        b.setX(0);
        assert_eq!(a.hashCode(), b.hashCode());
        assert_ne!(a, b);
    }
}
