//! Port of `picard/fingerprint/HaplotypeProbabilitiesFromContaminatorSequence.java` (owner: U-FP).
#![allow(non_snake_case)]
use super::{
    haplotype_probabilities::{
        Base, Genotype, HaplotypeProbabilities, NUM_GENOTYPES, SharedBlock, SharedTriple,
        equal_blocks, illegal_arg,
    },
    haplotype_probabilities_from_sequence::HaplotypeProbabilitiesFromSequence as Reads,
    haplotype_probabilities_using_log_likelihoods::{probability_log10, probability_pow10},
    snp::NativeSnp,
};
use crate::picard::util::math_util as math;
use ruhtsjdk::htsjdk::samtools::util::QualityUtil;
use rupicard_jdk::java::lang::{
    double,
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::{any::Any, cell::Cell, ops::Deref, rc::Rc};

type ModelMap = [[f64; NUM_GENOTYPES]; NUM_GENOTYPES];
pub struct HaplotypeProbabilitiesFromContaminatorSequence {
    inner: Reads,
    pub contamination: Cell<f64>,
    log_likelihood_map: Cell<ModelMap>,
    values_need_updating: Cell<bool>,
}

impl HaplotypeProbabilitiesFromContaminatorSequence {
    pub fn new(haplotype_block: Option<SharedBlock>, contamination: f64) -> JResult<Self> {
        let inner = Reads::new(haplotype_block);
        if contamination.is_nan() || contamination > 1.0 {
            return Err(illegal_arg(format!(
                "contamination must be <=1, found {}",
                double::toString(contamination)
            )));
        }
        if contamination < 0.0 {
            return Err(illegal_arg(format!(
                "contamination must be >=0, found {}",
                double::toString(contamination)
            )));
        }
        Ok(Self {
            inner,
            contamination: Cell::new(contamination),
            log_likelihood_map: Cell::new([[0.; NUM_GENOTYPES]; NUM_GENOTYPES]),
            values_need_updating: Cell::new(true),
        })
    }
    pub fn copy_of(other: Option<&Self>) -> JResult<Self> {
        let inner = Reads::copy_of(other.map(|p| &p.inner))?;
        let other = other.expect("superclass constructor rejects null");
        Ok(Self {
            inner,
            contamination: other.contamination.clone(),
            log_likelihood_map: other.log_likelihood_map.clone(),
            // The Java copy constructor always starts with a pending update.
            values_need_updating: Cell::new(true),
        })
    }
    pub fn addToProbs(&self, snp: Option<&NativeSnp>, base: u8, qual: i8) -> JResult<()> {
        self.assertSnpPartOfHaplotype(snp)?;
        self.values_need_updating.set(true);
        let snp = snp.expect("contains rejects null");
        let alt = if base == snp.getAllele1() {
            self.inner
                .obs_allele1
                .set(self.inner.obs_allele1.get().wrapping_add(1));
            false
        } else if base == snp.getAllele2() {
            self.inner
                .obs_allele2
                .set(self.inner.obs_allele2.get().wrapping_add(1));
            true
        } else {
            self.inner
                .obs_allele_other
                .set(self.inner.obs_allele_other.get().wrapping_add(1));
            return Ok(());
        };
        // The observation count changes before quality validation.
        let error =
            QualityUtil::getErrorProbabilityFromPhredScore(i32::from(qual)).map_err(|e| {
                JavaException {
                    class: "java.lang.ArrayIndexOutOfBoundsException",
                    message: Some(e.into()),
                }
            })?;
        let c = self.contamination.get();
        let mut m = self.log_likelihood_map.get();
        for cont in Genotype::values() {
            for main in Genotype::values() {
                let theta = 0.5 * ((1. - c) * main.v as f64 + c * cont.v as f64);
                let matched = if alt { theta } else { 1. - theta };
                let other = if !alt { theta } else { 1. - theta };
                m[cont.v][main.v] += probability_log10(matched * (1. - error) + other * error);
            }
        }
        self.log_likelihood_map.set(m);
        Ok(())
    }
    fn updateLikelihoods(&self) -> JResult<()> {
        if !self.values_need_updating.replace(false) {
            return Ok(());
        }
        let m = self.log_likelihood_map.get();
        let mut logs = [0.; NUM_GENOTYPES];
        for cont in Genotype::values() {
            let prior = self.getPriorProbablities()?.borrow().map(probability_log10);
            let values = math::sum_arrays(prior.as_slice(), m[cont.v].as_slice())?;
            let scale = math::max(values.as_slice())?;
            let mut sum = 0.;
            for value in values {
                sum += probability_pow10(value - scale);
            }
            logs[cont.v] = probability_log10(sum) + scale;
        }
        self.inner.setLogLikelihoods(Some(&logs))
    }
    pub fn deepCopy(&self) -> JResult<Self> {
        Self::copy_of(Some(self))
    }
    pub fn merge(&self, other: Option<&dyn HaplotypeProbabilities>) -> JResult<&Self> {
        self.inner.merge_for(self, other)?;
        let other = other.expect("superclass merge rejects null");
        let lhs = self.getHaplotype().expect("superclass merge checked block");
        let rhs = other.getHaplotype();
        if !equal_blocks(&lhs, rhs.as_ref())? {
            let mut msg =
                JStr::from("Mismatched haplotypes in call to HaplotypeProbabilities.merge(): ");
            msg.push_jstr(&lhs.borrow().toString());
            msg.push_str(", ");
            if let Some(h) = rhs {
                msg.push_jstr(&h.borrow().toString())
            } else {
                msg.push_str("null")
            }
            return Err(illegal_arg(msg));
        }
        let o = (other as &dyn Any)
            .downcast_ref::<Self>()
            .ok_or_else(|| illegal_arg("Can only merge HaplotypeProbabilities of same class."))?;
        if o.contamination.get() != self.contamination.get() {
            return Err(illegal_arg(
                "Can only merge HaplotypeProbabilitiesFromContaminatorSequence with the same contamination value.",
            ));
        }
        let mut m = self.log_likelihood_map.get();
        let other = o.log_likelihood_map.get();
        for cont in Genotype::values() {
            let merged = math::sum_arrays(m[cont.v].as_slice(), other[cont.v].as_slice())?;
            m[cont.v].copy_from_slice(&merged);
        }
        self.log_likelihood_map.set(m);
        self.values_need_updating.set(true);
        Ok(self)
    }
    pub fn getLikelihoods(&self) -> JResult<SharedTriple> {
        self.updateLikelihoods()?;
        self.inner.getLikelihoods()
    }
    pub fn getLogLikelihoods(&self) -> JResult<SharedTriple> {
        self.updateLikelihoods()?;
        self.inner.getLogLikelihoods()
    }
    // The log cache and the nine-model accumulator have independent
    // dirty flags. A clean posterior remains cached until a log getter.
    pub fn getPosteriorProbabilities(&self) -> JResult<SharedTriple> {
        self.inner
            .update_dependent_with(|| self.updateLikelihoods())?;
        self.inner.getPosteriorProbabilities()
    }
    pub fn getPosteriorProbabilities0(&self) -> JResult<Vec<f64>> {
        self.updateLikelihoods()?;
        self.inner.getPosteriorProbabilities0()
    }
    pub fn getLodMostProbableGenotype(&self) -> JResult<f64> {
        self.inner
            .update_dependent_with(|| self.updateLikelihoods())?;
        self.inner.getLodMostProbableGenotype()
    }
    pub fn setLogLikelihoods(&self, ll: Option<&[f64]>) -> JResult<()> {
        self.inner.set_logs_with(ll, || self.updateLikelihoods())
    }
    pub fn hasEvidence(&self) -> JResult<bool> {
        self.updateLikelihoods()?;
        Ok(self.inner.hasEvidence())
    }
}
type ContaminationModel = HaplotypeProbabilitiesFromContaminatorSequence;
impl Deref for ContaminationModel {
    type Target = Reads;
    fn deref(&self) -> &Reads {
        &self.inner
    }
}
impl HaplotypeProbabilities for ContaminationModel {
    fn base(&self) -> &Base {
        self.inner.base()
    }
    fn is_log_model(&self) -> bool {
        true
    }
    fn sequence_counts(&self) -> Option<[i32; 3]> {
        self.inner.sequence_counts()
    }
    fn getLikelihoods(&self) -> JResult<SharedTriple> {
        self.getLikelihoods()
    }
    fn getLogLikelihoods(&self) -> JResult<SharedTriple> {
        self.getLogLikelihoods()
    }
    fn getPosteriorProbabilities(&self) -> JResult<SharedTriple> {
        self.getPosteriorProbabilities()
    }
    fn getLodMostProbableGenotype(&self) -> JResult<f64> {
        self.getLodMostProbableGenotype()
    }
    fn getRepresentativeSnp(&self) -> JResult<Option<Rc<NativeSnp>>> {
        self.inner.getRepresentativeSnp()
    }
    fn merge(
        &self,
        other: Option<&dyn HaplotypeProbabilities>,
    ) -> JResult<&dyn HaplotypeProbabilities> {
        Ok(self.merge(other)?)
    }
    fn deepCopy(&self) -> JResult<Box<dyn HaplotypeProbabilities>> {
        Ok(Box::new(self.deepCopy()?))
    }
    fn getObsAllele1(&self) -> i32 {
        self.inner.getObsAllele1()
    }
    fn getObsAllele2(&self) -> i32 {
        self.inner.getObsAllele2()
    }
    fn getTotalObs(&self) -> i32 {
        self.inner.getTotalObs()
    }
    fn hasEvidence(&self) -> JResult<bool> {
        self.hasEvidence()
    }
}

#[cfg(test)]
mod tests {
    use super::super::haplotype_block::HaplotypeBlock;
    use super::*;
    use std::cell::RefCell;
    #[test]
    fn null_parent_failure_clears_pending_update() {
        let p = ContaminationModel::new(None, 0.5).unwrap();
        let h: &dyn HaplotypeProbabilities = &p;
        assert!(h.hasEvidence().is_err());
        assert!(!h.hasEvidence().unwrap());
        assert_eq!(*h.getLogLikelihoods().unwrap().borrow(), [0.; 3]);
    }
    #[test]
    fn cached_posterior_waits_for_an_explicit_log_read() {
        let block = Rc::new(RefCell::new(HaplotypeBlock::new(0.25)));
        let snp = Rc::new(
            NativeSnp::new(
                Some(Rc::new("n".into())),
                Some(Rc::new("1".into())),
                1,
                b'A',
                b'C',
                0.25,
                None,
            )
            .unwrap(),
        );
        block.borrow_mut().addSnp(Some(snp.clone())).unwrap();
        let p = ContaminationModel::new(Some(block), 0.25).unwrap();
        let live = p.getPosteriorProbabilities().unwrap();
        let old = *live.borrow();
        p.addToProbs(Some(&snp), b'A', 30).unwrap();
        assert_eq!(old, *p.getPosteriorProbabilities().unwrap().borrow());
        assert!(p.hasEvidence().unwrap());
        assert_ne!(old, *live.borrow());
        assert!(p.addToProbs(Some(&snp), b'C', -1).is_err());
        assert_eq!(p.getObsAllele2(), 1);
    }
}
