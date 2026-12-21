//! Port of `picard/sam/SamErrorMetric/BaseErrorCalculator.java` (owner: T31).

use super::read_base_stratification::ReadBaseStratification;
use ruhtsjdk::htsjdk::samtools::{
    reference::SAMLocusAndReference,
    util::{AlignmentType, RecordAndOffset, SequenceUtil},
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct BaseErrorCalculator {
    pub nBases: i64,
}

/// RuHTSJDK returns the error message from getReadBase. A missing array
/// fails before the JVM checks the offset.
pub(super) fn read_base(at: &RecordAndOffset) -> JResult<u8> {
    at.getReadBase()
        .map(|base| base as u8)
        .map_err(|message| JavaException {
            class: if at.getRecord().getReadBases().is_none() {
                "java.lang.NullPointerException"
            } else {
                "java.lang.ArrayIndexOutOfBoundsException"
            },
            message: Some(message.into()),
        })
}

#[allow(non_snake_case)]
impl BaseErrorCalculator {
    pub fn new() -> Self {
        Self::default()
    }

    /// Subclasses invoke the superclass explicitly. This prevents method
    /// lookup via Deref from bypassing the subclass implementation.
    pub fn addBase(
        base: &mut Self,
        at: &RecordAndOffset,
        _locus: &SAMLocusAndReference,
    ) -> JResult<()> {
        match at.getAlignmentType() {
            AlignmentType::Match => {
                if !SequenceUtil::isNoCall(read_base(at)?) {
                    base.nBases = base.nBases.wrapping_add(1);
                }
            }
            AlignmentType::Insertion => {
                if let Some(element) = ReadBaseStratification::getIndelElement(at)? {
                    base.nBases = base.nBases.wrapping_add(i64::from(element.getLength()));
                }
            }
            AlignmentType::Deletion => {}
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMSequenceRecord, util::LocusInfo};

    #[test]
    fn null_arrays_and_invalid_offsets_are_different_errors() {
        let locus = SAMLocusAndReference::new(
            LocusInfo::new(SAMSequenceRecord::new("chr1", 50).unwrap(), 1),
            b'A',
        );
        let mut base = BaseErrorCalculator::new();
        let mut record = SAMRecord::new(None);
        record.setReadBases(None);
        let missing = RecordAndOffset::new(record, -1);
        let err = BaseErrorCalculator::addBase(&mut base, &missing, &locus).unwrap_err();
        assert_eq!(err.class, "java.lang.NullPointerException");
        let mut record = SAMRecord::new(None);
        record.setReadBases(vec![b'A']);
        let end = RecordAndOffset::new(record, 1);
        let err = BaseErrorCalculator::addBase(&mut base, &end, &locus).unwrap_err();
        assert_eq!(err.class, "java.lang.ArrayIndexOutOfBoundsException");
        assert_eq!(base.nBases, 0);
    }
}
