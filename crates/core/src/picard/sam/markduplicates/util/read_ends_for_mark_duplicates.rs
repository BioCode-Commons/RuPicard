//! Port of `picard/sam/markduplicates/util/ReadEndsForMarkDuplicates.java` (owner: T15).

use ruhtsjdk::htsjdk::samtools::{
    DuplicateScoringStrategy, SAMRecord, SAMRecordError, ScoringStrategy,
};

pub(crate) const FR: u8 = 3;
pub(crate) const RF: u8 = 5;

// ReadEndsForMarkDuplicates.SIZE_OF includes reference and object overhead.
// The optional three barcode ints add 12. Neither is Rust's size_of.
pub(crate) fn size_of(barcodes: bool) -> i32 {
    if barcodes { 81 } else { 69 }
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct End {
    pub library: i16,
    pub barcode: [i32; 3],
    pub first: (i32, i32),
    pub orientation: u8,
    pub second: (i32, i32),
    pub tile: i16,
    pub x: i32,
    pub y: i32,
    pub index: i64,
    pub mate_index: i64,
    pub rg: i16,
    pub optical_orientation: u8,
    pub score: i16,
}

fn orientation(a: bool, b: bool) -> u8 {
    match (a, b) {
        (false, false) => 2,
        (false, true) => FR,
        (true, true) => 4,
        (true, false) => RF,
    }
}

impl End {
    pub fn fragment(
        rec: &SAMRecord,
        index: i64,
        scoring: ScoringStrategy,
    ) -> Result<Self, SAMRecordError> {
        let reverse = rec.getReadNegativeStrandFlag();
        let first = (
            rec.getReferenceIndex()?,
            if reverse {
                rec.getUnclippedEnd()?
            } else {
                rec.getUnclippedStart()?
            },
        );
        let score = DuplicateScoringStrategy::computeDuplicateScore(rec, scoring)?;
        let mate = if rec.getReadPairedFlag() && !rec.getMateUnmappedFlag()? {
            rec.getMateReferenceIndex()?
        } else {
            -1
        };
        Ok(Self {
            library: 0,
            barcode: [0; 3],
            first,
            orientation: u8::from(reverse),
            second: (mate, -1),
            tile: -1,
            x: -1,
            y: -1,
            index,
            mate_index: -1,
            rg: -1,
            optical_orientation: 255,
            score,
        })
    }

    pub fn paired(&self) -> bool {
        self.second.0 != -1
    }

    pub fn pair(mut self, other: Self, other_is_read_one: bool) -> Self {
        let a = self.orientation == 1;
        let b = other.orientation == 1;
        self.optical_orientation = if other_is_read_one {
            orientation(b, a)
        } else {
            orientation(a, b)
        };
        let slot = if other_is_read_one { 1 } else { 2 };
        self.barcode[slot] = other.barcode[slot];
        if other.first >= self.first {
            self.second = other.first;
            self.mate_index = other.index;
            self.orientation = orientation(a, b);
            if self.first == self.second && self.orientation == RF {
                self.orientation = FR;
            }
        } else {
            self.second = self.first;
            self.mate_index = self.index;
            self.first = other.first;
            self.index = other.index;
            self.orientation = orientation(b, a);
        }
        self.score = self.score.wrapping_add(other.score);
        self
    }

    fn group(&self) -> (i16, [i32; 3], (i32, i32), u8) {
        (self.library, self.barcode, self.first, self.orientation)
    }

    pub fn comparable(&self, other: &Self, pairs: bool) -> bool {
        self.group() == other.group() && (!pairs || self.second == other.second)
    }

    pub fn compare(&self, other: &Self) -> i32 {
        // ReadEndsMDComparator, including both final file indexes. Use a
        // total order even on malformed locations: Java's subtracting
        // comparator can violate its contract outside the coordinate range.
        let key = |e: &Self| (e.group(), e.second, e.tile, e.x, e.y, e.index, e.mate_index);
        key(self).cmp(&key(other)) as i32
    }
}
