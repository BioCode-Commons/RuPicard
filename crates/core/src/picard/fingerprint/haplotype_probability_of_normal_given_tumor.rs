//! Port of `picard/fingerprint/HaplotypeProbabilityOfNormalGivenTumor.java` (owner: U-FP).
#![allow(non_snake_case)]

use super::{
    haplotype_probabilities::{
        Base, Genotype, HaplotypeProbabilities, NUM_GENOTYPES, SharedTriple, equal_blocks,
    },
    snp::NativeSnp,
};
use crate::helpers::exceptions::{illegal_argument, null};
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JResult};
use std::{any::Any, rc::Rc};

type Matrix = [[f64; NUM_GENOTYPES]; NUM_GENOTYPES];
struct TransitionMatrixGenerator {
    transition_matrix: Matrix,
}
impl TransitionMatrixGenerator {
    fn new(p_loh: f64) -> Self {
        Self {
            transition_matrix: [
                [1.0, 0.0, 0.0],
                [p_loh / 2.0, 1.0 - p_loh, p_loh / 2.0],
                [0.0, 0.0, 1.0],
            ],
        }
    }
    fn get(&self) -> &Matrix {
        &self.transition_matrix
    }
}

/// Preserve the supplied tumor model's identity. A deep copy shares the
/// transition matrix and delegates the copy of evidence to the tumor model.
pub struct HaplotypeProbabilityOfNormalGivenTumor {
    base: Base,
    hp_of_tumor: Rc<dyn HaplotypeProbabilities>,
    transition_matrix: Rc<TransitionMatrixGenerator>,
}

impl HaplotypeProbabilityOfNormalGivenTumor {
    pub fn copy_of(other: Option<&Self>) -> JResult<Self> {
        let other = other.ok_or_else(|| null(r#"Cannot invoke "picard.fingerprint.HaplotypeProbabilityOfNormalGivenTumor.getHaplotype()" because "other" is null"#))?;
        Ok(Self {
            base: Base::new(other.getHaplotype()),
            transition_matrix: other.transition_matrix.clone(),
            hp_of_tumor: Rc::from(other.hp_of_tumor.deepCopy()?),
        })
    }
    pub fn new(hp_of_tumor: Option<Rc<dyn HaplotypeProbabilities>>, p_loh: f64) -> JResult<Self> {
        let hp_of_tumor = hp_of_tumor.ok_or_else(|| null(r#"Cannot invoke "picard.fingerprint.HaplotypeProbabilities.getHaplotype()" because "hpOfTumor" is null"#))?;
        Ok(Self {
            base: Base::new(hp_of_tumor.getHaplotype()),
            hp_of_tumor,
            transition_matrix: Rc::new(TransitionMatrixGenerator::new(p_loh)),
        })
    }
    pub fn getLikelihoods(&self) -> JResult<SharedTriple> {
        let normal = SharedTriple::default();
        let tumor = self.hp_of_tumor.getLikelihoods()?;
        let tumor = tumor.borrow();
        // Multiplication by the zero entries is observable for non-finite data.
        for g_n in Genotype::values() {
            let mut total = 0.0;
            for g_t in Genotype::values() {
                total += tumor[g_t.v] * self.transition_matrix.get()[g_n.v][g_t.v];
            }
            normal.borrow_mut()[g_n.v] = total;
        }
        Ok(normal)
    }
    pub fn getRepresentativeSnp(&self) -> JResult<Option<Rc<NativeSnp>>> {
        self.hp_of_tumor.getRepresentativeSnp()
    }
    pub fn merge(&self, other: Option<&dyn HaplotypeProbabilities>) -> JResult<&Self> {
        let lhs = self.getHaplotype();
        let other = other.ok_or_else(|| null(r#"Cannot invoke "picard.fingerprint.HaplotypeProbabilities.getHaplotype()" because "other" is null"#))?;
        let rhs = other.getHaplotype();
        let lhs = lhs.ok_or_else(|| null(r#"Cannot invoke "picard.fingerprint.HaplotypeBlock.equals(Object)" because the return value of "picard.fingerprint.HaplotypeProbabilityOfNormalGivenTumor.getHaplotype()" is null"#))?;
        if !equal_blocks(&lhs, rhs.as_ref())? {
            let mut msg =
                JStr::from("Mismatched haplotypes in call to HaplotypeProbabilities.merge(): ");
            msg.push_jstr(&lhs.borrow().toString());
            msg.push_str(", ");
            if let Some(h) = rhs {
                msg.push_jstr(&h.borrow().toString());
            } else {
                msg.push_str("null");
            }
            return Err(illegal_argument(msg));
        }
        let o = (other as &dyn Any).downcast_ref::<Self>().ok_or_else(|| {
            illegal_argument("Can only merge HaplotypeProbabilities of same class.")
        })?;
        self.hp_of_tumor.merge(Some(o.hp_of_tumor.as_ref()))?;
        Ok(self)
    }
    pub fn deepCopy(&self) -> JResult<Self> {
        Self::copy_of(Some(self))
    }
    pub fn getObsAllele1(&self) -> i32 {
        self.hp_of_tumor.getObsAllele1()
    }
    pub fn getObsAllele2(&self) -> i32 {
        self.hp_of_tumor.getObsAllele2()
    }
    pub fn getTotalObs(&self) -> i32 {
        self.hp_of_tumor.getTotalObs()
    }
    pub fn hasEvidence(&self) -> JResult<bool> {
        self.hp_of_tumor.hasEvidence()
    }
}
type NormalModel = HaplotypeProbabilityOfNormalGivenTumor;
impl HaplotypeProbabilities for NormalModel {
    fn base(&self) -> &Base {
        &self.base
    }
    fn getLikelihoods(&self) -> JResult<SharedTriple> {
        self.getLikelihoods()
    }
    fn getRepresentativeSnp(&self) -> JResult<Option<Rc<NativeSnp>>> {
        self.getRepresentativeSnp()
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
        self.getObsAllele1()
    }
    fn getObsAllele2(&self) -> i32 {
        self.getObsAllele2()
    }
    fn getTotalObs(&self) -> i32 {
        self.getTotalObs()
    }
    fn hasEvidence(&self) -> JResult<bool> {
        self.hasEvidence()
    }
}

#[cfg(test)]
mod tests {
    use super::super::{
        haplotype_block::HaplotypeBlock,
        haplotype_probabilities_from_sequence::HaplotypeProbabilitiesFromSequence,
    };
    use super::*;
    use std::cell::RefCell;
    #[test]
    fn transition_shares_input_and_performs_all_products() {
        let h = Rc::new(RefCell::new(HaplotypeBlock::new(0.25)));
        let seq = Rc::new(HaplotypeProbabilitiesFromSequence::new(Some(h)));
        let hp = NormalModel::new(Some(seq.clone()), 0.2).unwrap();
        let prior = seq.getLikelihoods().unwrap();
        *prior.borrow_mut() = [2., 4., 6.];
        let copy = hp.deepCopy().unwrap();
        let a = hp.getLikelihoods().unwrap();
        assert_eq!(*a.borrow(), [2., 4., 6.]);
        a.borrow_mut().fill(0.);
        assert_eq!(*hp.getLikelihoods().unwrap().borrow(), [2., 4., 6.]);
        prior.borrow_mut()[2] = f64::INFINITY;
        assert!(hp.getLikelihoods().unwrap().borrow()[0].is_nan());
        assert_eq!(*copy.getLikelihoods().unwrap().borrow(), [2., 4., 6.]);
        assert!(Rc::ptr_eq(&copy.transition_matrix, &hp.transition_matrix));
    }
}
