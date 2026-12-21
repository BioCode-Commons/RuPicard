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

pub(crate) use rupicard_spi::markdup_sort::End;

pub(crate) trait ReadEnd: Sized {
    fn fragment(
        rec: &SAMRecord,
        index: i64,
        scoring: ScoringStrategy,
    ) -> Result<Self, SAMRecordError>;
    fn paired(&self) -> bool;
    fn pair(self, other: Self, other_is_read_one: bool) -> Self;
    fn group(&self) -> (i16, [i32; 3], (i32, i32), u8);
    fn comparable(&self, other: &Self, pairs: bool) -> bool;
    fn compare(&self, other: &Self) -> i32;
}

fn orientation(a: bool, b: bool) -> u8 {
    match (a, b) {
        (false, false) => 2,
        (false, true) => FR,
        (true, true) => 4,
        (true, false) => RF,
    }
}

impl ReadEnd for End {
    fn fragment(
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

    fn paired(&self) -> bool {
        self.second.0 != -1
    }

    fn pair(mut self, other: Self, other_is_read_one: bool) -> Self {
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

    fn comparable(&self, other: &Self, pairs: bool) -> bool {
        self.group() == other.group() && (!pairs || self.second == other.second)
    }

    fn compare(&self, other: &Self) -> i32 {
        let key = |e: &Self| (e.group(), e.second, e.tile, e.x, e.y, e.index, e.mate_index);
        key(self).cmp(&key(other)) as i32
    }
}

/// Extrema across the entire collection, including earlier spills.
pub(crate) struct Ranges {
    bounds: [(i32, i32); 6],
}

impl Default for Ranges {
    fn default() -> Self {
        Self {
            bounds: [(i32::MAX, i32::MIN); 6],
        }
    }
}

impl Ranges {
    pub fn overflow(&mut self, e: &End) -> bool {
        // For each int subtraction in ReadEndsMDComparator, both operand orders
        // fit iff max - min <= Integer.MAX_VALUE. Byte/short differences always
        // fit and the barcode and file-index comparisons use Integer/Long.compare.
        // Thus on safe lists the stable tuple order agrees at every key, including
        // ties (the spill merge breaks those by nonnegative run number).
        let fields = [e.first.0, e.first.1, e.second.0, e.second.1, e.x, e.y];
        self.bounds.iter_mut().zip(fields).any(|((min, max), v)| {
            *min = (*min).min(v);
            *max = (*max).max(v);
            max.checked_sub(*min).is_none()
        })
    }
}

pub struct ReadEndsForMarkDuplicates;
#[allow(non_snake_case)]
impl ReadEndsForMarkDuplicates {
    pub fn isSingleEndReadKnownFragment(
        rec: &SAMRecord,
    ) -> crate::picard::cmdline::command_line_program::NativeResult<bool> {
        use super::super::mark_duplicates_for_flow_helper::MarkDuplicatesForFlowHelper;
        if rec.getReadUnmappedFlag() || rec.getReadPairedFlag() {
            return Ok(false);
        }
        if MarkDuplicatesForFlowHelper::isAdapterClipped(rec)? {
            return Ok(true);
        }
        Ok(if rec.getReadNegativeStrandFlag() {
            rec.getStart() != rec.getUnclippedStart()?
        } else {
            rec.getEnd()? != rec.getUnclippedEnd()?
        })
    }
}
