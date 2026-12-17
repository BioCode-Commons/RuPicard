//! Port of `picard/sam/markduplicates/util/ReadEndsForMateCigar.java` (owner: T17).

use super::optical_duplicate_finder::locate;
use super::read_ends_for_mark_duplicates::{End, FR, RF};
use crate::helpers::hts_records as hts;
use ruhtsjdk::htsjdk::samtools::{
    DuplicateScoringStrategy, SAMFileHeader, SAMRecord, SAMRecordError, SAMUtils, SAMUtilsError,
    ScoringStrategy,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use std::cmp::Reverse;

pub(crate) type Key = (i16, (i32, i32), Reverse<u8>, (i32, i32));

pub(crate) fn record_error<T: Transport>(ch: &mut Channel<T>, e: SAMRecordError) -> Fault {
    hts::exception(ch, e.className(), e.getMessageOrNull().map(str::to_owned))
}
pub(crate) fn utils_error<T: Transport>(ch: &mut Channel<T>, e: SAMUtilsError) -> Fault {
    hts::exception(ch, e.className(), Some(e.getMessage()))
}

fn orientation(a: bool, b: bool) -> u8 {
    match (a, b) {
        (false, false) => 2,
        (false, true) => FR,
        (true, true) => 4,
        (true, false) => RF,
    }
}

/// Only the live queue representatives need a record for late tie breaking.
pub(crate) struct Pending {
    pub end: End,
    pub record: SAMRecord,
}

impl Pending {
    pub fn new<T: Transport>(
        ch: &mut Channel<T>,
        header: &SAMFileHeader,
        record: SAMRecord,
        index: i64,
        library: i16,
        warned: &mut bool,
    ) -> Result<Self, Fault> {
        let reverse = record.getReadNegativeStrandFlag();
        let reference = record
            .getReferenceIndex()
            .map_err(|e| record_error(ch, e))?;
        let position = if reverse {
            record.getUnclippedEnd()
        } else {
            record.getUnclippedStart()
        }
        .map_err(|e| record_error(ch, e))?;
        let mut end = End {
            library,
            barcode: [0; 3],
            first: (reference, position),
            orientation: u8::from(reverse),
            second: (-1, -1),
            tile: -1,
            x: -1,
            y: -1,
            index,
            mate_index: -1,
            rg: -1,
            optical_orientation: 255,
            score: 0,
        };
        if record.getReadPairedFlag()
            && !record
                .getMateUnmappedFlag()
                .map_err(|e| record_error(ch, e))?
        {
            let mate = record
                .getMateNegativeStrandFlag()
                .map_err(|e| record_error(ch, e))?;
            end.second.0 = record
                .getMateReferenceIndex()
                .map_err(|e| record_error(ch, e))?;
            end.second.1 = if mate {
                SAMUtils::getMateUnclippedEnd(&record)
            } else {
                SAMUtils::getMateUnclippedStart(&record)
            }
            .map_err(|e| utils_error(ch, e))?;
            end.orientation = orientation(reverse, mate);
            end.optical_orientation = if record
                .getFirstOfPairFlag()
                .map_err(|e| record_error(ch, e))?
            {
                end.orientation
            } else {
                orientation(mate, reverse)
            };
        }
        let name = record
            .getReadName()
            .ok_or_else(|| Fault::Internal("missing read name".into()))?;
        locate(ch, &mut end, name, 0, warned)?;
        if end.tile != -1
            && let Some(id) = record
                .getStringAttribute("RG")
                .map_err(|e| record_error(ch, e.into()))?
        {
            let groups = header.getReadGroups();
            end.rg = groups
                .iter()
                .position(|rg| rg.getReadGroupId() == Some(id))
                .unwrap_or(groups.len()) as i16;
        }
        Ok(Self { end, record })
    }

    pub fn key(&self) -> Key {
        let e = self.end;
        (e.library, e.first, Reverse(e.orientation), e.second)
    }

    pub fn same_name<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        other: &Self,
    ) -> Result<bool, Fault> {
        let b = SAMUtils::getCanonicalRecordName(&other.record).map_err(|e| utils_error(ch, e))?;
        let a = SAMUtils::getCanonicalRecordName(&self.record).map_err(|e| utils_error(ch, e))?;
        Ok(a == b)
    }

    pub fn loses_to(&self, other: &Self, score: ScoringStrategy) -> Result<bool, SAMRecordError> {
        // MarkQueue already matched library, both coordinates and orientation.
        let a = &self.record;
        let b = &other.record;
        if a.getReadPairedFlag() != b.getReadPairedFlag() {
            return Ok(b.getReadPairedFlag());
        }
        let cmp = DuplicateScoringStrategy::compareWithMate(a, b, score, true)?;
        if cmp != 0 {
            return Ok(cmp > 0);
        }
        if a.getReadName() != b.getReadName() {
            return Ok(a.getReadName() > b.getReadName());
        }
        Ok(a.getReadPairedFlag() && !a.getFirstOfPairFlag()?)
    }
}
