//! Port of `picard/fingerprint/HaplotypeProbabilities.java` (owner: U-FP).

// Native probability models retain the mutable arrays returned by the original getters.
use crate::picard::{
    fingerprint::{
        diploid_genotype::DiploidGenotype, diploid_haplotype::DiploidHaplotype,
        haplotype_block::HaplotypeBlock, snp::NativeSnp,
    },
    util::math_util::{self as math, Log10},
};
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::{any::Any, cell::RefCell, rc::Rc};

pub type SharedBlock = Rc<RefCell<HaplotypeBlock>>;
pub type SharedTriple = Rc<RefCell<[f64; NUM_GENOTYPES]>>;

// A Java array allocated by a parent implementation is fresh on each call.
// Log-based overrides instead return their existing, mutable cache arrays.
pub(super) fn shared_triple(values: Vec<f64>) -> SharedTriple {
    Rc::new(RefCell::new(
        values.try_into().expect("one value per genotype"),
    ))
}

pub struct Base(Option<SharedBlock>);
impl Base {
    pub fn new(block: Option<SharedBlock>) -> Self {
        Self(block)
    }
}
pub(super) fn null_arg(message: &str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(message.into()),
    }
}
pub(super) fn illegal_arg(message: impl Into<JStr>) -> JavaException {
    JavaException {
        class: "java.lang.IllegalArgumentException",
        message: Some(message.into()),
    }
}
pub(super) fn equal_blocks(left: &SharedBlock, right: Option<&SharedBlock>) -> JResult<bool> {
    let Some(right) = right else { return Ok(false) };
    if Rc::ptr_eq(left, right) {
        return Ok(true);
    }
    left.borrow().equals(Some(&*right.borrow()))
}
/// The four abstract operations dispatch to the actual probability model.
/// Shared arrays retain the mutations visible through Java's getters.
#[allow(non_snake_case)]
pub trait HaplotypeProbabilities: Any {
    fn base(&self) -> &Base;
    fn is_log_model(&self) -> bool {
        false
    }
    /// A sequence subclass contributes counts even when invoked through a base reference.
    fn sequence_counts(&self) -> Option<[i32; 3]> {
        None
    }
    fn model_class(&self) -> &'static str {
        std::any::type_name::<Self>().rsplit("::").next().unwrap()
    }
    fn getHaplotype(&self) -> Option<SharedBlock> {
        self.base().0.clone()
    }
    fn getPriorProbablities(&self) -> JResult<SharedTriple> {
        let h=self.getHaplotype().ok_or_else(||null_arg(r#"Cannot invoke "picard.fingerprint.HaplotypeBlock.getHaplotypeFrequencies()" because the return value of "picard.fingerprint.HaplotypeProbabilities.getHaplotype()" is null"#))?;
        Ok(h.borrow().getHaplotypeFrequencies())
    }
    fn getPosteriorProbabilities(&self) -> JResult<SharedTriple> {
        math::p_normalize_vector(self.getPosteriorLikelihoods()?.as_slice()).map(shared_triple)
    }
    fn getPosteriorLikelihoods(&self) -> JResult<Vec<f64>> {
        let likelihoods = self.getLikelihoods()?;
        let prior = self.getPriorProbablities()?;
        math::multiply(likelihoods.borrow().as_slice(), prior.borrow().as_slice())
    }
    fn getLikelihoods(&self) -> JResult<SharedTriple>;
    fn getLogLikelihoods(&self) -> JResult<SharedTriple> {
        use super::haplotype_probabilities_using_log_likelihoods::probability_log10;
        Ok(Rc::new(RefCell::new(
            self.getLikelihoods()?.borrow().map(probability_log10),
        )))
    }
    fn getRepresentativeSnp(&self) -> JResult<Option<Rc<NativeSnp>>>;
    fn getObsAllele1(&self) -> i32 {
        0
    }
    fn getObsAllele2(&self) -> i32 {
        0
    }
    fn getTotalObs(&self) -> i32 {
        0
    }
    fn hasEvidence(&self) -> JResult<bool> {
        Ok(true)
    }
    fn merge(
        &self,
        other: Option<&dyn HaplotypeProbabilities>,
    ) -> JResult<&dyn HaplotypeProbabilities>;
    fn getMostLikelyIndex(&self) -> JResult<usize> {
        let p = *self.getPosteriorProbabilities()?.borrow();
        Ok(if p[0] > p[1] && p[0] > p[2] {
            0
        } else if p[1] > p[2] {
            1
        } else {
            2
        })
    }
    fn getMostLikelyHaplotype(&self) -> JResult<DiploidHaplotype> {
        Ok(DiploidHaplotype::values()[self.getMostLikelyIndex()?])
    }
    fn getMostLikelyGenotype(&self, snp: Option<&NativeSnp>) -> JResult<DiploidGenotype> {
        self.assertSnpPartOfHaplotype(snp)?;
        snp.expect("contains rejects null")
            .getGenotype(Some(self.getMostLikelyHaplotype()?))
    }
    fn assertSnpPartOfHaplotype(&self, snp: Option<&NativeSnp>) -> JResult<()> {
        let h=self.base().0.as_ref().ok_or_else(||null_arg(r#"Cannot invoke "picard.fingerprint.HaplotypeBlock.contains(picard.fingerprint.Snp)" because "this.haplotypeBlock" is null"#))?.borrow();
        if h.contains(snp)? {
            return Ok(());
        }
        let mut msg = JStr::from("Snp ");
        msg.push_jstr(&snp.expect("contains rejects null").toString());
        msg.push_str(" does not belong to haplotype ");
        msg.push_jstr(&h.toString());
        msg.push_str(".");
        Err(illegal_arg(msg))
    }
    fn scaledEvidenceProbabilityUsingGenotypeFrequencies(
        &self,
        freq: Option<&[f64]>,
    ) -> JResult<f64> {
        let likelihoods = self.getLikelihoods()?;
        math::sum(math::multiply(likelihoods.borrow().as_slice(), freq)?.as_slice())
    }
    fn shiftedLogEvidenceProbabilityUsingGenotypeFrequencies(
        &self,
        freq: Option<&[f64]>,
    ) -> JResult<f64> {
        Ok(Log10::get_log_value(
            self.scaledEvidenceProbabilityUsingGenotypeFrequencies(freq)?,
        ))
    }
    fn shiftedLogEvidenceProbabilityGivenOtherEvidence(
        &self,
        other: Option<&dyn HaplotypeProbabilities>,
    ) -> JResult<f64> {
        let other=other.ok_or_else(||null_arg(r#"Cannot invoke "picard.fingerprint.HaplotypeProbabilities.getHaplotype()" because "otherHp" is null"#))?;
        let rhs = other.getHaplotype();
        let lhs=self.base().0.as_ref().ok_or_else(||null_arg(r#"Cannot invoke "picard.fingerprint.HaplotypeBlock.equals(Object)" because "this.haplotypeBlock" is null"#))?;
        if !equal_blocks(lhs, rhs.as_ref())? {
            return Err(illegal_arg(
                "Haplotypes are from different HaplotypeBlocks!",
            ));
        }
        self.shiftedLogEvidenceProbabilityUsingGenotypeFrequencies(Some(
            &other.getPosteriorLikelihoods()?,
        ))
    }
    fn shiftedLogEvidenceProbability(&self) -> JResult<f64> {
        let prior = self.getPriorProbablities()?;
        self.shiftedLogEvidenceProbabilityUsingGenotypeFrequencies(Some(prior.borrow().as_slice()))
    }
    fn getLodMostProbableGenotype(&self) -> JResult<f64> {
        let mut best = 0.0;
        let mut second = 0.0;
        for p in *self.getPosteriorProbabilities()?.borrow() {
            if p > best {
                second = best;
                best = p;
            } else if p > second {
                second = p;
            }
        }
        Ok(Log10::get_log_value(best) - Log10::get_log_value(second))
    }
    fn deepCopy(&self) -> JResult<Box<dyn HaplotypeProbabilities>>;
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub struct Genotype {
    pub v: usize,
}
impl Genotype {
    const fn new(v: usize) -> Self {
        Self { v }
    }
    pub const HOM_ALLELE1: Self = Self::new(0);
    pub const HET_ALLELE12: Self = Self::new(1);
    pub const HOM_ALLELE2: Self = Self::new(2);
    pub const fn values() -> [Self; 3] {
        [Self::HOM_ALLELE1, Self::HET_ALLELE12, Self::HOM_ALLELE2]
    }
}
pub const NUM_GENOTYPES: usize = Genotype::values().len();
