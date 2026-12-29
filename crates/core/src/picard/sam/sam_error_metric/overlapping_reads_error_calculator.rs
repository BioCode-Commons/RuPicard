//! Port of `picard/sam/SamErrorMetric/OverlappingReadsErrorCalculator.java` (owner: T31).

use super::{
    base_calculator::BaseCalculator,
    base_error_calculator::{BaseErrorCalculator, read_base},
    overlapping_error_metric::OverlappingErrorMetric,
};
use crate::helpers::exceptions::{null, record_error};
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord,
    reference::SAMLocusAndReference,
    util::{LocusInfo, RecordAndOffset, SequenceUtil, fast_hash::FastHashMap},
};
use rupicard_jdk::java::lang::throwable::JResult;
use std::{
    cell::RefCell,
    ops::{Deref, DerefMut},
};

// Equivalence: EQP-SAM-ERROR-BATCHES
/// The reads of the locus that a calculator has asked for last. Java shares this table across
/// calculator instances, including the initial position of zero. A change of reference alone does
/// not invalidate it.
///
/// Here each thread has a table. A thread that gets loci from another one starts with
/// `ReadNameSets::none` and gives back what it has at the end.
pub struct ReadNameSets {
    /// `None` differs from the position of every locus.
    position: Option<i32>,
    named: FastHashMap<String, Vec<RecordAndOffset>>,
    unnamed: Vec<RecordAndOffset>,
}

thread_local! {
    static READ_NAME_SETS: RefCell<ReadNameSets> = RefCell::default();
}

/// What Java has when the program starts.
impl Default for ReadNameSets {
    fn default() -> Self {
        Self {
            position: Some(0),
            ..Self::none()
        }
    }
}

impl ReadNameSets {
    pub fn none() -> Self {
        Self {
            position: None,
            named: FastHashMap::default(),
            unnamed: Vec::new(),
        }
    }

    /// Makes this the table of the thread and returns the one that it had.
    pub fn install(self) -> Self {
        READ_NAME_SETS.replace(self)
    }

    /// The position in the table of this thread.
    pub fn current() -> Option<i32> {
        READ_NAME_SETS.with_borrow(|sets| sets.position)
    }

    /// Whether a calculator has filled this table.
    pub fn is_filled(&self) -> bool {
        self.position.is_some()
    }

    fn candidates(&self, name: Option<&str>) -> &[RecordAndOffset] {
        match name {
            Some(name) => self.named.get(name).map_or(&[], Vec::as_slice),
            None => &self.unnamed,
        }
    }

    fn candidates_mut(&mut self, name: Option<&str>) -> &mut Vec<RecordAndOffset> {
        match name {
            Some(name) => self.named.entry(name.to_owned()).or_default(),
            None => &mut self.unnamed,
        }
    }
}

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct OverlappingReadsErrorCalculator {
    base: BaseErrorCalculator,
    pub nBothDisagreeWithReference: i64,
    pub nDisagreeWithRefAndMate: i64,
    pub nThreeWaysDisagreement: i64,
    pub nTotalBasesWithOverlappingReads: i64,
}

impl Deref for OverlappingReadsErrorCalculator {
    type Target = BaseErrorCalculator;

    fn deref(&self) -> &Self::Target {
        &self.base
    }
}

impl DerefMut for OverlappingReadsErrorCalculator {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.base
    }
}

#[allow(non_snake_case)]
impl OverlappingReadsErrorCalculator {
    pub fn new() -> Self {
        Self::default()
    }

    // Java's updateReadNameSet, and `find` with the table.
    fn with_read_name_sets<T>(
        locus: &LocusInfo,
        find: impl FnOnce(&ReadNameSets) -> JResult<T>,
    ) -> JResult<T> {
        READ_NAME_SETS.with_borrow_mut(|sets| {
            if Some(locus.getPosition()) != sets.position {
                sets.named.clear();
                sets.unnamed.clear();
                for at in locus.getRecordAndOffsets() {
                    let name = at.getRecord().tryGetReadName().map_err(record_error)?;
                    sets.candidates_mut(name).push(at.clone());
                }
                sets.position = Some(locus.getPosition());
            }
            find(sets)
        })
    }
}

#[allow(non_snake_case)]
impl BaseCalculator for OverlappingReadsErrorCalculator {
    type Metric = OverlappingErrorMetric;

    fn addBase(&mut self, at: &RecordAndOffset, locus: &SAMLocusAndReference) -> JResult<()> {
        BaseErrorCalculator::addBase(&mut self.base, at, locus)?;
        let base = read_base(at)?;
        let record = at.getRecord();

        let mate = Self::with_read_name_sets(locus.getLocus(), |sets| {
            // Java takes the first match in a HashSet of object identities.
            // For ambiguous records we retain input order. Distinct eligible
            // mates with different bases can therefore give different scores.
            for candidate in sets.candidates(record.tryGetReadName().map_err(record_error)?) {
                if self.areReadsMates(record, candidate.getRecord())? {
                    return read_base(candidate).map(Some);
                }
            }
            Ok(None)
        })?;
        let Some(mate) = mate else {
            return Ok(());
        };
        // Reading a mate at an invalid offset can fail even for a no-call.
        if SequenceUtil::isNoCall(base) || SequenceUtil::isNoCall(mate) {
            return Ok(());
        }

        self.nTotalBasesWithOverlappingReads = self.nTotalBasesWithOverlappingReads.wrapping_add(1);
        let reference = locus.getReferenceBase();
        if SequenceUtil::basesEqual(base, reference) {
            return Ok(());
        }
        let agrees_with_mate = SequenceUtil::basesEqual(base, mate);
        let mate_agrees_with_ref = SequenceUtil::basesEqual(mate, reference);
        if agrees_with_mate {
            self.nBothDisagreeWithReference = self.nBothDisagreeWithReference.wrapping_add(1);
        } else if mate_agrees_with_ref {
            self.nDisagreeWithRefAndMate = self.nDisagreeWithRefAndMate.wrapping_add(1);
        } else {
            self.nThreeWaysDisagreement = self.nThreeWaysDisagreement.wrapping_add(1);
        }
        Ok(())
    }

    fn addCounts(&mut self, other: &Self) {
        let Self {
            base,
            nBothDisagreeWithReference,
            nDisagreeWithRefAndMate,
            nThreeWaysDisagreement,
            nTotalBasesWithOverlappingReads,
        } = other;
        BaseErrorCalculator::addCounts(&mut self.base, base);
        for (sum, count) in [
            (
                &mut self.nBothDisagreeWithReference,
                nBothDisagreeWithReference,
            ),
            (&mut self.nDisagreeWithRefAndMate, nDisagreeWithRefAndMate),
            (&mut self.nThreeWaysDisagreement, nThreeWaysDisagreement),
            (
                &mut self.nTotalBasesWithOverlappingReads,
                nTotalBasesWithOverlappingReads,
            ),
        ] {
            *sum = sum.wrapping_add(*count);
        }
    }

    fn getSuffix(&self) -> &'static str {
        "overlapping_error"
    }

    fn getMetric(&self) -> OverlappingErrorMetric {
        OverlappingErrorMetric::with_values(
            Some(String::new()),
            self.nBases,
            self.nTotalBasesWithOverlappingReads,
            self.nDisagreeWithRefAndMate,
            self.nBothDisagreeWithReference,
            self.nThreeWaysDisagreement,
        )
    }
}

#[allow(non_snake_case)]
impl OverlappingReadsErrorCalculator {
    pub fn areReadsMates(&self, read1: &SAMRecord, read2: &SAMRecord) -> JResult<bool> {
        let name = read1.tryGetReadName().map_err(record_error)?.ok_or_else(|| null(
            r#"Cannot invoke "String.equals(Object)" because the return value of "htsjdk.samtools.SAMRecord.getReadName()" is null"#
        ))?;
        // Only the first record is checked for pairing. HTSJDK can throw on
        // the second record's flags even if later tests would reject it.
        Ok(Some(name) == read2.tryGetReadName().map_err(record_error)?
            && read1.getReadPairedFlag()
            && read1.getFirstOfPairFlag().map_err(record_error)?
                != read2.getFirstOfPairFlag().map_err(record_error)?
            && read1.getSecondOfPairFlag().map_err(record_error)?
                != read2.getSecondOfPairFlag().map_err(record_error)?
            && !read1.getReadUnmappedFlag()
            && !read2.getReadUnmappedFlag()
            && !read1.isSecondaryAlignment()
            && !read2.isSecondaryAlignment()
            && read1.getMateAlignmentStart() == read2.getAlignmentStart()
            && read1.getMateReferenceIndex().map_err(record_error)?
                == read2.getReferenceIndex().map_err(record_error)?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::samtools::SAMSequenceRecord;

    fn record(name: Option<&str>, first: bool, base: u8) -> SAMRecord {
        let mut r = SAMRecord::new(None);
        r.setReadName(name);
        r.setReadPairedFlag(true);
        r.setFirstOfPairFlag(first);
        r.setSecondOfPairFlag(!first);
        r.setAlignmentStart(101);
        r.setMateAlignmentStart(101);
        r.setReadBases(vec![base]);
        r
    }

    fn locus(contig: &str, position: i32, mate: RecordAndOffset) -> SAMLocusAndReference {
        let mut info = LocusInfo::new(SAMSequenceRecord::new(contig, 200).unwrap(), position);
        info.add(mate);
        SAMLocusAndReference::new(info, b'A')
    }

    #[test]
    fn mate_checks_short_circuit_in_java_order() {
        let calc = OverlappingReadsErrorCalculator::new();
        let first = record(Some("x"), true, b'T');
        let mut other = record(Some("y"), false, b'A');
        other.setReadPairedFlag(false);
        assert!(!calc.areReadsMates(&first, &other).unwrap());
        other.setReadName("x");
        assert_eq!(
            calc.areReadsMates(&first, &other).unwrap_err().class,
            "java.lang.IllegalStateException"
        );
        other.setReadPairedFlag(true);
        other.setMateAlignmentStart(900);
        other.setSupplementaryAlignmentFlag(true);
        assert!(calc.areReadsMates(&first, &other).unwrap());
        let unnamed = record(None, true, b'C');
        assert_eq!(
            calc.areReadsMates(&unnamed, &other).unwrap_err().class,
            "java.lang.NullPointerException"
        );
    }

    #[test]
    fn cache_uses_position_across_instances_and_skips_no_calls_after_mate_access() {
        let mut one = OverlappingReadsErrorCalculator::new();
        let mut two = OverlappingReadsErrorCalculator::new();
        let observed = RecordAndOffset::new(record(Some("x"), true, b'C'), 0);
        let mate = |base, offset| RecordAndOffset::new(record(Some("x"), false, base), offset);
        one.addBase(&observed, &locus("chr1", 101, mate(b'C', 0)))
            .unwrap();
        two.addBase(&observed, &locus("chr2", 101, mate(b'A', 0)))
            .unwrap();
        assert_eq!(two.nBothDisagreeWithReference, 1);
        two.addBase(&observed, &locus("chr2", 102, mate(b'A', 0)))
            .unwrap();
        two.addBase(&observed, &locus("chr2", 103, mate(b'G', 0)))
            .unwrap();
        let no_call = RecordAndOffset::new(record(Some("x"), true, b'N'), 0);
        let err = two
            .addBase(&no_call, &locus("chr2", 104, mate(b'A', 1)))
            .unwrap_err();
        assert_eq!(err.class, "java.lang.ArrayIndexOutOfBoundsException");
        let metric = two.getMetric();
        assert_eq!(metric.TOTAL_BASES, 3);
        assert_eq!(metric.NUM_BASES_WITH_OVERLAPPING_READS, 3);
        assert_eq!(metric.NUM_DISAGREES_WITH_REFERENCE_ONLY, 1);
        assert_eq!(metric.NUM_DISAGREES_WITH_REF_AND_MATE, 1);
        assert_eq!(metric.NUM_THREE_WAYS_DISAGREEMENT, 1);
        assert_eq!(metric.COVARIATE.as_deref(), Some(""));
        assert_eq!(two.getSuffix(), "overlapping_error");
    }
}
