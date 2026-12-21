//! Port of `picard/sam/markduplicates/util/ReadEndsForMarkDuplicatesWithBarcodes.java` (owner: T15).

use super::read_ends_for_mark_duplicates::ReadEndsForMarkDuplicates;
use crate::picard::sam::util::physical_location::DelegatesLocation;
use std::ops::{Deref, DerefMut};

#[derive(Debug, Default)]
pub struct ReadEndsForMarkDuplicatesWithBarcodes {
    pub read: ReadEndsForMarkDuplicates,
    pub barcode: i32,
    pub read_one_barcode: i32,
    pub read_two_barcode: i32,
}

impl Deref for ReadEndsForMarkDuplicatesWithBarcodes {
    type Target = ReadEndsForMarkDuplicates;
    fn deref(&self) -> &Self::Target {
        &self.read
    }
}
impl DerefMut for ReadEndsForMarkDuplicatesWithBarcodes {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.read
    }
}

impl DelegatesLocation for ReadEndsForMarkDuplicatesWithBarcodes {}

impl Clone for ReadEndsForMarkDuplicatesWithBarcodes {
    fn clone(&self) -> Self {
        Self::from_barcoded(self)
    }
}

#[allow(non_snake_case)]
impl ReadEndsForMarkDuplicatesWithBarcodes {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn from_read(read: &ReadEndsForMarkDuplicates) -> Self {
        Self {
            read: ReadEndsForMarkDuplicates::from_read(read),
            barcode: 0,
            read_one_barcode: 0,
            read_two_barcode: 0,
        }
    }

    pub fn from_barcoded(read: &Self) -> Self {
        Self {
            read: ReadEndsForMarkDuplicates::from_read(&read.read),
            barcode: read.barcode,
            read_one_barcode: read.read_one_barcode,
            read_two_barcode: read.read_two_barcode,
        }
    }

    pub const fn getSizeOf() -> i32 {
        ReadEndsForMarkDuplicates::getSizeOf() + 3 * 4
    }
}

#[cfg(test)]
mod tests {
    use super::ReadEndsForMarkDuplicatesWithBarcodes as Barcoded;

    #[test]
    fn copies_use_the_declared_constructor_type() {
        let mut source = Barcoded::new();
        source.barcode = -34;
        source.read_one_barcode = 9182;
        source.read_two_barcode = i32::MIN;
        source.read1_index_in_file = i64::MAX;
        source.read1_coordinate = -18;
        source.score = i16::MIN;
        source.is_optical_duplicate = true;
        source.duplicate_set_size = 4;
        let plain = Barcoded::from_read(&source);
        let copy = source.clone();
        assert_eq!(
            (
                plain.barcode,
                plain.read_one_barcode,
                plain.read_two_barcode
            ),
            (0, 0, 0)
        );
        assert_eq!(
            (copy.barcode, copy.read_one_barcode, copy.read_two_barcode),
            (-34, 9182, i32::MIN)
        );
        for value in [plain, copy] {
            assert_eq!(value.toString(), "9223372036854775807 -18 -32768");
            assert!(!value.is_optical_duplicate);
            assert_eq!(value.duplicate_set_size, -1);
        }
        assert!(source.is_optical_duplicate);
        assert_eq!(source.duplicate_set_size, 4);
        assert_eq!(Barcoded::getSizeOf(), 81);
    }
}
