//! Port of `picard/sam/markduplicates/util/ReadEndsForMarkDuplicates.java` (owner: T15).

use ruhtsjdk::htsjdk::samtools::SAMRecord;

use super::read_ends::ReadEnds;
use crate::picard::sam::util::physical_location::DelegatesLocation;
use std::ops::{Deref, DerefMut};

/// Compact sort row for duplicate marking read-end comparisons.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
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
/// Read-end state for duplicate scoring and spill records. The two file
/// indices are signed 64-bit offsets, even when the coordinates fit in i32.
#[derive(Debug)]
pub struct ReadEndsForMarkDuplicates {
    pub ends: ReadEnds,
    pub score: i16,
    pub read1_index_in_file: i64,
    pub read2_index_in_file: i64,
    pub duplicate_set_size: i32,
}

impl Default for ReadEndsForMarkDuplicates {
    fn default() -> Self {
        Self::new()
    }
}

impl Deref for ReadEndsForMarkDuplicates {
    type Target = ReadEnds;
    fn deref(&self) -> &ReadEnds {
        &self.ends
    }
}

impl DerefMut for ReadEndsForMarkDuplicates {
    fn deref_mut(&mut self) -> &mut ReadEnds {
        &mut self.ends
    }
}

impl DelegatesLocation for ReadEndsForMarkDuplicates {}

impl Clone for ReadEndsForMarkDuplicates {
    fn clone(&self) -> Self {
        Self::from_read(self)
    }
}

#[allow(non_snake_case)]
impl ReadEndsForMarkDuplicates {
    // Picard estimates memory for the sort buffer using a fixed JVM object cost.
    pub const SIZE_OF: i32 = 1 + 5 * 2 + 5 * 4 + 8 * 2 + 1 + 8 + 13;

    pub const fn getSizeOf() -> i32 {
        Self::SIZE_OF
    }

    pub fn new() -> Self {
        Self {
            ends: ReadEnds::default(),
            score: 0,
            read1_index_in_file: -1,
            read2_index_in_file: -1,
            duplicate_set_size: -1,
        }
    }

    /// Picard's copy constructor omits both the transient optical flag
    /// and the duplicate set size. This also affects barcode decoding.
    pub fn from_read(read: &Self) -> Self {
        Self {
            ends: ReadEnds {
                is_optical_duplicate: false,
                ..read.ends
            },
            score: read.score,
            read1_index_in_file: read.read1_index_in_file,
            read2_index_in_file: read.read2_index_in_file,
            duplicate_set_size: -1,
        }
    }

    pub fn toString(&self) -> String {
        format!(
            "{} {} {}",
            self.read1_index_in_file, self.read1_coordinate, self.score
        )
    }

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
