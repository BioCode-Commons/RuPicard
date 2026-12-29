//! Port of `picard/sam/SamErrorMetric/SimpleErrorCalculator.java` (owner: T31).

use super::{
    base_calculator::BaseCalculator,
    base_error_calculator::{BaseErrorCalculator, read_base},
    base_error_metric::BaseErrorMetric,
};
use ruhtsjdk::htsjdk::samtools::{
    reference::SAMLocusAndReference,
    util::{AlignmentType, RecordAndOffset, SequenceUtil},
};
use rupicard_jdk::java::lang::throwable::JResult;
use std::ops::{Deref, DerefMut};

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct SimpleErrorCalculator {
    base: BaseErrorCalculator,
    pub nMismatchingBases: i64,
}

impl SimpleErrorCalculator {
    pub fn new() -> Self {
        Self::default()
    }
}

impl Deref for SimpleErrorCalculator {
    type Target = BaseErrorCalculator;

    fn deref(&self) -> &Self::Target {
        &self.base
    }
}

impl DerefMut for SimpleErrorCalculator {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.base
    }
}

#[allow(non_snake_case)]
impl BaseCalculator for SimpleErrorCalculator {
    type Metric = BaseErrorMetric;

    fn addBase(&mut self, at: &RecordAndOffset, locus: &SAMLocusAndReference) -> JResult<()> {
        BaseErrorCalculator::addBase(&mut self.base, at, locus)?;
        if at.getAlignmentType() == AlignmentType::Match {
            let base = read_base(at)?;
            if !SequenceUtil::isNoCall(base)
                && !SequenceUtil::basesEqual(base, locus.getReferenceBase())
            {
                self.nMismatchingBases = self.nMismatchingBases.wrapping_add(1);
            }
        }
        Ok(())
    }

    fn addCounts(&mut self, other: &Self) {
        let Self {
            base,
            nMismatchingBases,
        } = other;
        BaseErrorCalculator::addCounts(&mut self.base, base);
        self.nMismatchingBases = self.nMismatchingBases.wrapping_add(*nMismatchingBases);
    }

    fn getSuffix(&self) -> &'static str {
        "error"
    }

    fn getMetric(&self) -> BaseErrorMetric {
        BaseErrorMetric::with_values(Some(String::new()), self.nBases, self.nMismatchingBases)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMSequenceRecord, util::LocusInfo};

    #[test]
    fn ignores_no_calls_and_scores_only_aligned_bases() {
        let locus = SAMLocusAndReference::new(
            LocusInfo::new(SAMSequenceRecord::new("chr1", 20).unwrap(), 1),
            b'A',
        );
        let mut calc = SimpleErrorCalculator::new();
        for base in b"aNn.T" {
            let mut record = SAMRecord::new(None);
            record.setReadBases(vec![*base]);
            calc.addBase(&RecordAndOffset::new(record, 0), &locus)
                .unwrap();
        }
        let before = calc.getMetric();
        let mut record = SAMRecord::new(None);
        record.setCigarString("5I");
        let insertion = RecordAndOffset::withAlignmentType(record, 0, AlignmentType::Insertion);
        calc.addBase(&insertion, &locus).unwrap();
        let after = calc.getMetric();
        assert_eq!((before.TOTAL_BASES, before.ERROR_BASES), (2, 1));
        assert_eq!((after.TOTAL_BASES, after.ERROR_BASES), (7, 1));
        assert_eq!(after.COVARIATE.as_deref(), Some(""));
        assert_eq!(after.Q_SCORE, 0);
        assert_eq!(calc.getSuffix(), "error");
    }
}
