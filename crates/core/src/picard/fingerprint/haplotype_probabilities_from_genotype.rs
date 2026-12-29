//! Port of picard/fingerprint/HaplotypeProbabilitiesFromGenotype.java (owner: U-FP).
#![allow(non_snake_case)]
use super::haplotype_probabilities::{
    Base, Genotype, HaplotypeProbabilities, SharedBlock, SharedTriple, equal_blocks,
};
use crate::helpers::exceptions::{illegal_argument, null};
use crate::picard::fingerprint::snp::NativeSnp;
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JResult};
use std::{any::Any, cell::RefCell, rc::Rc};

pub struct HaplotypeProbabilitiesFromGenotype {
    inner: Base,
    snp: Option<Rc<NativeSnp>>,
    likelihoods: SharedTriple,
}
impl HaplotypeProbabilitiesFromGenotype {
    pub fn deepCopy(&self) -> Self {
        let [aa, ab, bb] = *self.likelihoods.borrow();
        Self::new(self.snp.clone(), self.getHaplotype(), aa, ab, bb)
    }
    pub fn copy_of(other: Option<&Self>) -> JResult<Self> {
        let other =
            other.ok_or_else(|| null(r#"Cannot read field "snp" because "other" is null"#))?;
        Ok(other.deepCopy())
    }
    pub fn new(
        snp: Option<Rc<NativeSnp>>,
        block: Option<SharedBlock>,
        aa: f64,
        ab: f64,
        bb: f64,
    ) -> Self {
        Self {
            inner: Base::new(block),
            snp,
            likelihoods: Rc::new(RefCell::new([aa, ab, bb])),
        }
    }
    pub fn getRepresentativeSnp(&self) -> Option<Rc<NativeSnp>> {
        self.snp.clone()
    }
    pub fn getLikelihoods(&self) -> SharedTriple {
        self.likelihoods.clone()
    }
    pub fn merge(&self, other: Option<&dyn HaplotypeProbabilities>) -> JResult<&Self> {
        let lhs = self.getHaplotype();
        let other=other.ok_or_else(||null(r#"Cannot invoke "picard.fingerprint.HaplotypeProbabilities.getHaplotype()" because "other" is null"#))?;
        let rhs = other.getHaplotype();
        let lhs=lhs.ok_or_else(||null(r#"Cannot invoke "picard.fingerprint.HaplotypeBlock.equals(Object)" because the return value of "picard.fingerprint.HaplotypeProbabilitiesFromGenotype.getHaplotype()" is null"#))?;
        if !equal_blocks(&lhs, rhs.as_ref())? {
            let mut message =
                JStr::from("Mismatched haplotypes in call to HaplotypeProbabilities.merge(): ");
            message.push_jstr(&lhs.borrow().toString());
            message.push_str(", ");
            if let Some(rhs) = rhs {
                message.push_jstr(&rhs.borrow().toString());
            } else {
                message.push_str("null");
            }
            return Err(illegal_argument(message));
        }
        if !(other as &dyn Any).is::<Self>() {
            return Err(illegal_argument(
                "Can only merge HaplotypeProbabilities of same class.",
            ));
        }
        // The two operands can denote the same instance.
        let values = *other.getLikelihoods()?.borrow();
        let mut current = self.likelihoods.borrow_mut();
        for g in Genotype::values() {
            current[g.v] *= values[g.v];
        }
        Ok(self)
    }
}
// Keep the trait-object adapters separate from the concrete covariant returns.
type GenotypeModel = HaplotypeProbabilitiesFromGenotype;
impl HaplotypeProbabilities for GenotypeModel {
    fn base(&self) -> &Base {
        &self.inner
    }
    fn getRepresentativeSnp(&self) -> JResult<Option<Rc<NativeSnp>>> {
        Ok(Self::getRepresentativeSnp(self))
    }
    fn getLikelihoods(&self) -> JResult<SharedTriple> {
        Ok(Self::getLikelihoods(self))
    }
    fn merge(
        &self,
        other: Option<&dyn HaplotypeProbabilities>,
    ) -> JResult<&dyn HaplotypeProbabilities> {
        Ok(Self::merge(self, other)?)
    }
    fn deepCopy(&self) -> JResult<Box<dyn HaplotypeProbabilities>> {
        Ok(Box::new(Self::deepCopy(self)))
    }
}
#[cfg(test)]
impl HaplotypeProbabilitiesFromGenotype {
    /// All fields but the block
    pub(super) fn state(&self) -> String {
        let Self {
            inner: _,
            snp,
            likelihoods,
        } = self;
        format!("{snp:?} {likelihoods:?}")
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::picard::fingerprint::{
        diploid_haplotype::DiploidHaplotype, haplotype_block::HaplotypeBlock,
    };
    #[test]
    fn merge_shares_the_block_and_copies_the_array() {
        let h = Rc::new(RefCell::new(HaplotypeBlock::new(0.25)));
        let item = HaplotypeProbabilitiesFromGenotype::new(None, Some(h.clone()), 0.5, 0.25, 0.125);
        let copy = item.deepCopy();
        let first = item.getLikelihoods();
        assert!(std::ptr::eq(item.merge(Some(&item)).unwrap(), &item));
        assert_eq!(*first.borrow(), [0.25, 0.0625, 0.015625]);
        assert_eq!(*copy.getLikelihoods().borrow(), [0.5, 0.25, 0.125]);
        assert!(Rc::ptr_eq(&copy.getHaplotype().unwrap(), &h));
        assert!(Rc::ptr_eq(
            &copy.getPriorProbablities().unwrap(),
            &item.getPriorProbablities().unwrap()
        ));
    }
    #[test]
    fn ties_select_the_last_genotype() {
        let h = Rc::new(RefCell::new(HaplotypeBlock::new(0.5)));
        let item = HaplotypeProbabilitiesFromGenotype::new(None, Some(h), 2.0, 1.0, 2.0);
        assert_eq!(item.getMostLikelyHaplotype().unwrap(), DiploidHaplotype::aa);
        assert_eq!(item.getLodMostProbableGenotype().unwrap(), 0.0);
        assert!(
            item.scaledEvidenceProbabilityUsingGenotypeFrequencies(Some(&[]))
                .is_err()
        );
    }
}
