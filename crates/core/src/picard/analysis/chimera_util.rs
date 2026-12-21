//! Port of `picard/analysis/ChimeraUtil.java` (owner: U-SAMUTIL).

use ruhtsjdk::htsjdk::samtools::{
    PairOrientation, SAMRecord, SAMRecordError, SamPairError, SamPairUtil,
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    collections::BTreeSet,
    sync::{LazyLock, RwLock, atomic::AtomicI32},
};

/// PairOrientation's Ord follows its Java declaration order, as does EnumSet.
pub type OrientationSet = BTreeSet<PairOrientation>;

/// These are mutable class defaults. Neither overload substitutes the
/// defaults for an explicit null set or any supplied size limit.
pub static DEFAULT_INSERT_SIZE_LIMIT: AtomicI32 = AtomicI32::new(100_000);
pub static DEFAULT_EXPECTED_ORIENTATIONS: LazyLock<RwLock<Option<OrientationSet>>> =
    LazyLock::new(|| RwLock::new(Some(OrientationSet::from([PairOrientation::FR]))));

pub struct ChimeraUtil;

fn null_pointer(message: &'static str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(message.into()),
    }
}

fn null_read() -> JavaException {
    null_pointer(
        r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadPairedFlag()" because "rec" is null"#,
    )
}

fn record_error(error: SAMRecordError) -> JavaException {
    JavaException {
        class: error.className(),
        message: error.getMessageOrNull().map(Into::into),
    }
}

fn pair_error(error: SamPairError) -> JavaException {
    match error {
        SamPairError::Record(e) => record_error(e),
        SamPairError::Sam(e) => JavaException {
            class: e.getClassName(),
            message: e.getMessage().map(Into::into),
        },
    }
}

fn has_sa(record: &SAMRecord) -> JResult<bool> {
    // getAttribute accepts all SAM types, including an empty string and zero.
    Ok(record
        .getAttribute("SA")
        .map_err(|e| record_error(e.into()))?
        .is_some())
}

#[allow(non_snake_case)]
impl ChimeraUtil {
    pub fn isChimeric(
        rec: Option<&SAMRecord>,
        max_insert_size: i32,
        expected_orientations: Option<&OrientationSet>,
    ) -> JResult<bool> {
        if !Self::isMappedPair(rec)? {
            return Ok(false);
        }
        let rec = rec.ok_or_else(null_read)?;
        // Math.abs(Integer.MIN_VALUE) returns the same negative integer.
        Ok(rec.getInferredInsertSize().wrapping_abs() > max_insert_size
            || rec.getReferenceIndex().map_err(record_error)?
                != rec.getMateReferenceIndex().map_err(record_error)?
            || !Self::matchesExpectedOrientations(Some(rec), expected_orientations)?)
    }

    pub fn isChimericPair(
        r1: Option<&SAMRecord>,
        r2: Option<&SAMRecord>,
        max_insert_size: i32,
        expected_orientations: Option<&OrientationSet>,
    ) -> JResult<bool> {
        // The two-record overload checks flags only on r1. If size already
        // decides the result, even a missing second record goes unnoticed.
        if !Self::isMappedPair(r1)? {
            return Ok(false);
        }
        let r1 = r1.ok_or_else(null_read)?;
        if r1.getInferredInsertSize().wrapping_abs() > max_insert_size {
            return Ok(true);
        }
        let reference = r1.getReferenceIndex().map_err(record_error)?;
        let r2 = r2.ok_or_else(|| {
            null_pointer(
                r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReferenceIndex()" because "r2" is null"#,
            )
        })?;
        Ok(reference != r2.getReferenceIndex().map_err(record_error)?
            || !Self::matchesExpectedOrientations(Some(r1), expected_orientations)?
            || has_sa(r2)?)
    }

    pub fn isMappedPair(rec: Option<&SAMRecord>) -> JResult<bool> {
        let rec = rec.ok_or_else(null_read)?;
        Ok(rec.getReadPairedFlag()
            && !rec.getReadUnmappedFlag()
            && !rec.getMateUnmappedFlag().map_err(record_error)?)
    }

    pub fn matchesExpectedOrientations(
        rec: Option<&SAMRecord>,
        expected_orientations: Option<&OrientationSet>,
    ) -> JResult<bool> {
        let rec = rec.ok_or_else(|| {
            null_pointer(
                r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadNegativeStrandFlag()" because "record" is null"#,
            )
        })?;
        // Java evaluates the argument to contains before its null receiver
        // check. A bad MC tag can therefore be the first failure.
        let orientation = SamPairUtil::getPairOrientation(rec).map_err(pair_error)?;
        let expected = expected_orientations.ok_or_else(|| {
            null_pointer(
                r#"Cannot invoke "java.util.Set.contains(Object)" because "expectedOrientations" is null"#,
            )
        })?;
        Ok(expected.contains(&orientation) && !has_sa(rec)?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::samtools::SAMTagValue;

    #[test]
    fn mapping_and_size_short_circuit_without_a_second_read() {
        let mut first = SAMRecord::new(None);
        assert!(!ChimeraUtil::isChimericPair(Some(&first), None, -1, None).unwrap());
        first.setFlags(1);
        first.setInferredInsertSize(-101);
        assert!(ChimeraUtil::isChimericPair(Some(&first), None, 100, None).unwrap());
        let missing = ChimeraUtil::isChimericPair(Some(&first), None, 101, None).unwrap_err();
        assert!(missing.to_string().contains(r#"because "r2" is null"#));
        first.setInferredInsertSize(i32::MIN);
        let tandem = OrientationSet::from([PairOrientation::TANDEM]);
        assert!(!ChimeraUtil::isChimeric(Some(&first), 0, Some(&tandem)).unwrap());
        assert!(ChimeraUtil::isChimeric(Some(&first), 0, Some(&OrientationSet::new())).unwrap());
    }

    #[test]
    fn first_record_supplies_both_flags_and_orientation() {
        let mut first = SAMRecord::new(None);
        first.setFlags(33);
        first.setInferredInsertSize(10);
        let mut second = SAMRecord::new(None);
        second.setFlags(4);
        let expected = OrientationSet::from([PairOrientation::FR]);
        assert!(
            !ChimeraUtil::isChimericPair(Some(&first), Some(&second), 10, Some(&expected)).unwrap()
        );
        second.setAttribute("SA", SAMTagValue::Integer(0)).unwrap();
        assert!(
            ChimeraUtil::isChimericPair(Some(&first), Some(&second), 10, Some(&expected)).unwrap()
        );
        first
            .setAttribute("SA", SAMTagValue::String(String::new()))
            .unwrap();
        assert!(ChimeraUtil::isChimeric(Some(&first), 10, Some(&expected)).unwrap());
    }

    #[test]
    fn an_invalid_orientation_argument_precedes_the_missing_set() {
        let mut rec = SAMRecord::new(None);
        rec.setFlags(33);
        rec.setAttribute("MC", SAMTagValue::String("bad".into()))
            .unwrap();
        assert_eq!(
            ChimeraUtil::matchesExpectedOrientations(Some(&rec), None)
                .unwrap_err()
                .to_string(),
            "java.lang.IllegalArgumentException: Malformed CIGAR string: bad"
        );
        assert_eq!(
            ChimeraUtil::isMappedPair(None).unwrap_err().class,
            "java.lang.NullPointerException"
        );
    }
}
