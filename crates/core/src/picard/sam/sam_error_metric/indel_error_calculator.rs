//! Port of `picard/sam/SamErrorMetric/IndelErrorCalculator.java` (owner: T31).

use super::{
    base_calculator::BaseCalculator, base_error_calculator::BaseErrorCalculator,
    indel_error_metric::IndelErrorMetric, read_base_stratification::ReadBaseStratification,
};
use ruhtsjdk::htsjdk::samtools::{
    reference::SAMLocusAndReference,
    util::{AlignmentType, RecordAndOffset},
};
use rupicard_jdk::java::lang::throwable::JResult;
use std::ops::{Deref, DerefMut};

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct IndelErrorCalculator {
    base: BaseErrorCalculator,
    pub nInsertions: i64,
    pub nInsertedBases: i64,
    pub nDeletions: i64,
    pub nDeletedBases: i64,
}

impl IndelErrorCalculator {
    pub fn new() -> Self {
        Self::default()
    }
}

impl Deref for IndelErrorCalculator {
    type Target = BaseErrorCalculator;

    fn deref(&self) -> &Self::Target {
        &self.base
    }
}

impl DerefMut for IndelErrorCalculator {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.base
    }
}

#[allow(non_snake_case)]
impl BaseCalculator for IndelErrorCalculator {
    type Metric = IndelErrorMetric;

    fn addBase(&mut self, at: &RecordAndOffset, locus: &SAMLocusAndReference) -> JResult<()> {
        BaseErrorCalculator::addBase(&mut self.base, at, locus)?;
        // A failed insertion lookup in the superclass prevents its event count.
        // Deletions are counted here before a lookup can fail.
        match at.getAlignmentType() {
            AlignmentType::Insertion => {
                self.nInsertions = self.nInsertions.wrapping_add(1);
                if let Some(element) = ReadBaseStratification::getIndelElement(at)? {
                    self.nInsertedBases = self
                        .nInsertedBases
                        .wrapping_add(i64::from(element.getLength()));
                }
            }
            AlignmentType::Deletion => {
                self.nDeletions = self.nDeletions.wrapping_add(1);
                if let Some(element) = ReadBaseStratification::getIndelElement(at)? {
                    self.nDeletedBases = self
                        .nDeletedBases
                        .wrapping_add(i64::from(element.getLength()));
                }
            }
            AlignmentType::Match => {}
        }
        Ok(())
    }

    fn addCounts(&mut self, other: &Self) {
        let Self {
            base,
            nInsertions,
            nInsertedBases,
            nDeletions,
            nDeletedBases,
        } = other;
        BaseErrorCalculator::addCounts(&mut self.base, base);
        self.nInsertions = self.nInsertions.wrapping_add(*nInsertions);
        self.nInsertedBases = self.nInsertedBases.wrapping_add(*nInsertedBases);
        self.nDeletions = self.nDeletions.wrapping_add(*nDeletions);
        self.nDeletedBases = self.nDeletedBases.wrapping_add(*nDeletedBases);
    }

    fn getSuffix(&self) -> &'static str {
        "indel_error"
    }

    fn getMetric(&self) -> IndelErrorMetric {
        IndelErrorMetric::with_values(
            Some(String::new()),
            self.nBases,
            self.nInsertions,
            self.nInsertedBases,
            self.nDeletions,
            self.nDeletedBases,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMSequenceRecord, util::LocusInfo};

    fn at(cigar: &str, offset: i32, kind: AlignmentType) -> RecordAndOffset {
        let mut record = SAMRecord::new(None);
        record.setCigarString(cigar);
        RecordAndOffset::withAlignmentType(record, offset, kind)
    }

    #[test]
    fn mutation_order_and_wrapping_counts_match_java() {
        use AlignmentType::{Deletion, Insertion};
        let locus = SAMLocusAndReference::new(
            LocusInfo::new(SAMSequenceRecord::new("chr1", 50).unwrap(), 1),
            b'T',
        );
        let mut calc = IndelErrorCalculator::new();
        assert!(calc.addBase(&at("1I", -1, Insertion), &locus).is_err());
        assert!(calc.addBase(&at("1D", -2, Deletion), &locus).is_err());
        assert_eq!((calc.nInsertions, calc.nDeletions), (0, 1));
        calc.nBases = i64::MAX;
        calc.nInsertedBases = i64::MAX;
        calc.addBase(&at("1M1I", 1, Insertion), &locus).unwrap();
        calc.addBase(&at("3D", -1, Deletion), &locus).unwrap();
        calc.addBase(&at("*", 0, Insertion), &locus).unwrap();
        let row = calc.getMetric();
        assert_eq!((row.NUM_INSERTIONS, row.NUM_DELETIONS), (2, 2));
        assert_eq!(
            (row.TOTAL_BASES, row.NUM_INSERTED_BASES),
            (i64::MIN, i64::MIN)
        );
        assert_eq!(row.NUM_DELETED_BASES, 3);
        assert_eq!(row.ERROR_BASES, i64::MIN + 3);
        assert_eq!(calc.getSuffix(), "indel_error");
    }
}
