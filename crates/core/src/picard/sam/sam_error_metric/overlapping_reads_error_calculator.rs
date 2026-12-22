//! Port of `picard/sam/SamErrorMetric/OverlappingReadsErrorCalculator.java` (owner: T31).

use super::{
    base_calculator::BaseCalculator,
    base_error_calculator::{BaseErrorCalculator, read_base},
    overlapping_error_metric::OverlappingErrorMetric,
    read_base_stratification::ReadBaseStratification,
};
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord, SAMRecordError,
    reference::SAMLocusAndReference,
    util::{AlignmentType, LocusInfo, RecordAndOffset, SequenceUtil},
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    collections::HashMap,
    ops::{Deref, DerefMut},
    sync::{LazyLock, Mutex, MutexGuard},
};

// Java shares this table across calculator instances, including the initial
// position of zero. A change of reference alone does not invalidate it.
#[derive(Default)]
struct ReadNameSets {
    position: i32,
    named: HashMap<String, Vec<RecordAndOffset>>,
    unnamed: Vec<RecordAndOffset>,
}

static READ_NAME_SETS: LazyLock<Mutex<ReadNameSets>> = LazyLock::new(Mutex::default);

impl ReadNameSets {
    fn candidates(&mut self, name: Option<&str>) -> &mut Vec<RecordAndOffset> {
        match name {
            Some(name) => self.named.entry(name.to_owned()).or_default(),
            None => &mut self.unnamed,
        }
    }
}

fn null_pointer(message: &str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(message.into()),
    }
}

fn sam_failure(err: SAMRecordError) -> JavaException {
    JavaException {
        class: err.className(),
        message: err.getMessageOrNull().map(Into::into),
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

    pub fn updateReadNameSet(locus: &LocusInfo) {
        drop(Self::read_name_sets(locus));
    }

    // Hold the guard through selection so another caller cannot replace the
    // entire table between refreshing the position and looking up a name.
    fn read_name_sets(locus: &LocusInfo) -> MutexGuard<'static, ReadNameSets> {
        let mut sets = READ_NAME_SETS.lock().unwrap_or_else(|err| err.into_inner());
        if locus.getPosition() != sets.position {
            sets.named.clear();
            sets.unnamed.clear();
            for at in locus.getRecordAndOffsets() {
                sets.candidates(at.getReadName()).push(at.clone());
            }
            sets.position = locus.getPosition();
        }
        sets
    }
}

#[allow(non_snake_case)]
impl BaseCalculator for OverlappingReadsErrorCalculator {
    type Metric = OverlappingErrorMetric;

    fn addBase(&mut self, at: &RecordAndOffset, locus: &SAMLocusAndReference) -> JResult<()> {
        BaseErrorCalculator::addBase(&mut self.base, at, locus)?;
        let base = read_base(at)?;
        let record = at.getRecord();

        let mate = {
            let mut sets = Self::read_name_sets(locus.getLocus());
            let mut first = None;
            // Java takes the first match in a HashSet of object identities.
            // For ambiguous records we retain input order. Distinct eligible
            // mates with different bases can therefore give different scores.
            for candidate in sets.candidates(record.getReadName()) {
                if self.areReadsMates(record, candidate.getRecord())? {
                    first = Some(read_base(candidate)?);
                    break;
                }
            }
            first
        };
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
        let name = read1.getReadName().ok_or_else(|| null_pointer(
            r#"Cannot invoke "String.equals(Object)" because the return value of "htsjdk.samtools.SAMRecord.getReadName()" is null"#
        ))?;
        // Only the first record is checked for pairing. HTSJDK can throw on
        // the second record's flags even if later tests would reject it.
        Ok(Some(name) == read2.getReadName()
            && read1.getReadPairedFlag()
            && read1.getFirstOfPairFlag().map_err(sam_failure)?
                != read2.getFirstOfPairFlag().map_err(sam_failure)?
            && read1.getSecondOfPairFlag().map_err(sam_failure)?
                != read2.getSecondOfPairFlag().map_err(sam_failure)?
            && !read1.getReadUnmappedFlag()
            && !read2.getReadUnmappedFlag()
            && !read1.isSecondaryAlignment()
            && !read2.isSecondaryAlignment()
            && read1.getMateAlignmentStart() == read2.getAlignmentStart()
            && read1.getMateReferenceIndex().map_err(sam_failure)?
                == read2.getReferenceIndex().map_err(sam_failure)?)
    }

    /// Java accepts nullable arguments. A missing locus fails after updating
    /// the base count and reading the base, before accessing the name table.
    pub fn add_base_nullable(
        &mut self,
        at: Option<&RecordAndOffset>,
        locus: Option<&SAMLocusAndReference>,
    ) -> JResult<()> {
        let at = at.ok_or_else(|| null_pointer(
            r#"Cannot invoke "htsjdk.samtools.util.SamLocusIterator$RecordAndOffset.getAlignmentType()" because "recordAndOffset" is null"#
        ))?;
        if let Some(locus) = locus {
            return self.addBase(at, locus);
        }
        // The typed superclass requires a locus even though it only reads
        // the alignment. Preserve the same mutation and exception order.
        let increment = match at.getAlignmentType() {
            AlignmentType::Match => i64::from(!SequenceUtil::isNoCall(read_base(at)?)),
            AlignmentType::Insertion => ReadBaseStratification::getIndelElement(at)?
                .map_or(0, |element| i64::from(element.getLength())),
            AlignmentType::Deletion => 0,
        };
        self.nBases = self.nBases.wrapping_add(increment);
        read_base(at)?;
        Err(null_pointer(
            r#"Cannot invoke "htsjdk.samtools.reference.SamLocusAndReferenceIterator$SAMLocusAndReference.getLocus()" because "locusAndRef" is null"#,
        ))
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
    fn null_locus_preserves_partial_count_and_read_failures() {
        let mut calc = OverlappingReadsErrorCalculator::new();
        let at = RecordAndOffset::new(record(Some("x"), true, b'C'), 0);
        assert_eq!(
            calc.add_base_nullable(None, None).unwrap_err().class,
            "java.lang.NullPointerException"
        );
        assert_eq!(calc.nBases, 0);
        assert_eq!(
            calc.add_base_nullable(Some(&at), None).unwrap_err().class,
            "java.lang.NullPointerException"
        );
        assert_eq!(calc.nBases, 1);
        let bad = RecordAndOffset::new(record(Some("x"), true, b'C'), -1);
        assert_eq!(
            calc.add_base_nullable(Some(&bad), None).unwrap_err().class,
            "java.lang.ArrayIndexOutOfBoundsException"
        );
        assert_eq!(calc.nBases, 1);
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
