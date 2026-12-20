//! Port of `picard/sam/SamErrorMetric/OverlappingReadsErrorCalculator.java` (owner: T31).

use crate::helpers::hts_dupmisc::record_error;
use crate::helpers::hts_records::exception;
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord, SAMRecordError,
    util::{LocusInfo, RecordAndOffset, SequenceUtil},
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use std::collections::BTreeMap;

#[derive(Default)]
pub(super) struct Mates {
    position: i32,
    reads: BTreeMap<String, Vec<RecordAndOffset>>,
}

fn mates(a: &SAMRecord, b: &SAMRecord) -> Result<bool, SAMRecordError> {
    Ok(a.getReadPairedFlag()
        && a.getFirstOfPairFlag()? != b.getFirstOfPairFlag()?
        && a.getSecondOfPairFlag()? != b.getSecondOfPairFlag()?
        && !a.getReadUnmappedFlag()
        && !b.getReadUnmappedFlag()
        && !a.isSecondaryAlignment()
        && !b.isSecondaryAlignment()
        && a.getMateAlignmentStart() == b.getAlignmentStart()
        && a.getMateReferenceIndex()? == b.getReferenceIndex()?)
}

impl Mates {
    // Picard refreshes this table by position only. Insertions and
    // deletions may ask for a mate but never populate the table.
    pub fn observe<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        locus: &LocusInfo,
        read: &SAMRecord,
        base: u8,
        reference: u8,
    ) -> Result<[i64; 4], Fault> {
        if locus.getPosition() != self.position {
            self.reads.clear();
            self.position = locus.getPosition();
            for r in locus.getRecordAndOffsets() {
                self.reads
                    .entry(r.getReadName().unwrap_or_default().to_owned())
                    .or_default()
                    .push(r.clone());
            }
        }
        let mut other = None;
        if let Some(list) = self.reads.get(read.getReadName().unwrap_or_default()) {
            for candidate in list {
                if mates(read, candidate.getRecord()).map_err(|e| record_error(ch, &e))? {
                    let b = candidate.getReadBase().map_err(|msg| {
                        exception(ch, "java.lang.ArrayIndexOutOfBoundsException", Some(msg))
                    })? as u8;
                    // Distinct bases on multiple indistinguishable mates
                    // require the identity order of the original objects.
                    if other.is_some_and(|v| v != b) {
                        return Err(Fault::Internal(
                            "ambiguous overlapping mate identity order".into(),
                        ));
                    }
                    other = Some(b);
                }
            }
        }
        let mut delta = [0; 4];
        if let Some(b) = other
            && !SequenceUtil::isNoCall(base)
            && !SequenceUtil::isNoCall(b)
        {
            delta[0] = 1;
            if !SequenceUtil::basesEqual(base, reference) {
                if SequenceUtil::basesEqual(base, b) {
                    delta[1] = 1;
                } else if SequenceUtil::basesEqual(b, reference) {
                    delta[2] = 1;
                } else {
                    delta[3] = 1;
                }
            }
        }
        Ok(delta)
    }
}
