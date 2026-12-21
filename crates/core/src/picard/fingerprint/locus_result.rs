//! Port of `picard/fingerprint/LocusResult.java` (owner: U-FP).
// Copyright (c) 2010 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

use super::{diploid_genotype::DiploidGenotype, snp::NativeSnp};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::rc::Rc;

/// A comparison preserves the caller's SNP, including its shared panel list.
/// Distinct results can compare as zero when they occupy the same coordinate.
#[derive(Debug)]
pub struct LocusResult {
    snp: Option<Rc<NativeSnp>>,
    expectedGenotype: Option<DiploidGenotype>,
    mostLikelyGenotype: Option<DiploidGenotype>,
    allele1Count: i32,
    allele2Count: i32,
    lodGenotype: f64,
    lExpectedSample: f64,
    lRandomSample: f64,
    lodExpectedSampleTumorNormal: f64,
    lodExpectedSampleNormalTumor: f64,
}

impl LocusResult {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        snp: Option<Rc<NativeSnp>>,
        expectedGenotype: Option<DiploidGenotype>,
        mostLikelyGenotype: Option<DiploidGenotype>,
        allele1Count: i32,
        allele2Count: i32,
        lodGenotype: f64,
        lExpectedSample: f64,
        lRandomSample: f64,
        lodGenotypeTumorNormal: f64,
        lodGenotypeNormalTumor: f64,
    ) -> Self {
        Self {
            snp,
            expectedGenotype,
            mostLikelyGenotype,
            allele1Count,
            allele2Count,
            lodGenotype,
            lExpectedSample,
            lRandomSample,
            lodExpectedSampleTumorNormal: lodGenotypeTumorNormal,
            lodExpectedSampleNormalTumor: lodGenotypeNormalTumor,
        }
    }
    pub fn getSnp(&self) -> Option<Rc<NativeSnp>> {
        self.snp.clone()
    }
    pub fn getExpectedGenotype(&self) -> Option<DiploidGenotype> {
        self.expectedGenotype
    }
    pub fn getMostLikelyGenotype(&self) -> Option<DiploidGenotype> {
        self.mostLikelyGenotype
    }
    pub fn getAllele1Count(&self) -> i32 {
        self.allele1Count
    }
    pub fn getAllele2Count(&self) -> i32 {
        self.allele2Count
    }
    pub fn getLodGenotype(&self) -> f64 {
        self.lodGenotype
    }
    pub fn getLodExpectedSampleNormalTumor(&self) -> f64 {
        self.lodExpectedSampleNormalTumor
    }
    pub fn getLodExpectedSampleTumorNormal(&self) -> f64 {
        self.lodExpectedSampleTumorNormal
    }
    pub fn lExpectedSample(&self) -> f64 {
        self.lExpectedSample
    }
    pub fn lRandomSample(&self) -> f64 {
        self.lRandomSample
    }
    pub fn compareTo(&self, that: Option<&Self>) -> JResult<i32> {
        let null = |message: &str| JavaException {
            class: "java.lang.NullPointerException",
            message: Some(message.into()),
        };
        // Java evaluates that.snp before attempting the call on this.snp.
        let that = that.ok_or_else(|| null(r#"Cannot read field "snp" because "that" is null"#))?;
        let snp=self.snp.as_deref().ok_or_else(||null(
            r#"Cannot invoke "picard.fingerprint.Snp.compareTo(picard.fingerprint.Snp)" because "this.snp" is null"#))?;
        snp.compareTo(that.snp.as_deref())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn result(snp: Option<Rc<NativeSnp>>) -> LocusResult {
        LocusResult::new(
            snp,
            None,
            Some(DiploidGenotype::GT),
            i32::MAX,
            -17,
            f64::from_bits(0xfff8_0000_0000_0005),
            -0.0,
            0.0,
            3.5,
            -0.25,
        )
    }
    fn locus(pos: i32) -> Rc<NativeSnp> {
        Rc::new(
            NativeSnp::new(
                None,
                Some(Rc::new("chr1".into())),
                pos,
                b'A',
                b'C',
                0.25,
                None,
            )
            .unwrap(),
        )
    }
    #[test]
    fn keeps_directional_scores_and_noncanonical_nan() {
        let a = result(None);
        assert_eq!(a.getLodExpectedSampleNormalTumor(), -0.25);
        assert_eq!(a.getLodExpectedSampleTumorNormal(), 3.5);
        assert_eq!(a.getLodGenotype().to_bits(), 0xfff8_0000_0000_0005);
        assert_eq!(a.lExpectedSample().to_bits(), 1 << 63);
        assert_eq!(a.lRandomSample().to_bits(), 0);
        assert_eq!(a.getExpectedGenotype(), None);
        assert_eq!(a.getMostLikelyGenotype(), Some(DiploidGenotype::GT));
        assert_eq!(a.getAllele1Count(), i32::MAX);
        assert_eq!(a.getAllele2Count(), -17);
    }
    #[test]
    fn shared_snp_and_wrapping_coordinates() {
        let r = locus(i32::MIN);
        let a = result(Some(r.clone()));
        assert!(Rc::ptr_eq(&r, &a.getSnp().unwrap()));
        assert_eq!(
            a.compareTo(Some(&result(Some(locus(i32::MAX))))).unwrap(),
            1
        );
        assert_eq!(
            a.compareTo(Some(&result(Some(locus(i32::MIN))))).unwrap(),
            0
        );
    }
    #[test]
    fn null_other_precedes_null_snp() {
        let a = result(None);
        assert_eq!(
            a.compareTo(None).unwrap_err().message.unwrap().to_string(),
            r#"Cannot read field "snp" because "that" is null"#
        );
        assert!(
            a.compareTo(Some(&a))
                .unwrap_err()
                .message
                .unwrap()
                .to_string()
                .contains("this.snp")
        );
    }
}
