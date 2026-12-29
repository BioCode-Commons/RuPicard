//! Port of `picard/fingerprint/CappedHaplotypeProbabilities.java` (owner: U-FP).
#![allow(non_snake_case)]
use super::{
    haplotype_probabilities::{HaplotypeProbabilities, SharedTriple},
    haplotype_probabilities_using_log_likelihoods::{
        HaplotypeProbabilitiesUsingLogLikelihoods as Logs, LogModel,
    },
};
use crate::helpers::exceptions::null;
use crate::picard::util::math_util as math;
use rupicard_jdk::java::lang::throwable::JResult;
use std::ops::Deref;

pub struct CappedHaplotypeProbabilities {
    inner: Logs,
    cap: f64,
}
impl CappedHaplotypeProbabilities {
    pub fn new(source: Option<&dyn HaplotypeProbabilities>, cap: f64) -> JResult<Self> {
        let source=source.ok_or_else(||null(r#"Cannot invoke "picard.fingerprint.HaplotypeProbabilities.getHaplotype()" because "haplotypeProbabilities" is null"#))?;
        let inner = Logs::new(source.getHaplotype());
        let logs = source.getLogLikelihoods()?;
        let shifted = math::subtract_max(logs.borrow().as_slice())?;
        let capped = math::cap_from_below(shifted.as_slice(), cap)?;
        inner.setLogLikelihoods(Some(&capped))?;
        Ok(Self { inner, cap })
    }
    pub fn deepCopy(&self) -> JResult<Self> {
        // The Java copy re-applies the cap, even following a merge.
        Self::new(Some(self), self.cap)
    }
    pub fn getLogLikelihoods(&self) -> SharedTriple {
        self.inner.getLogLikelihoods()
    }
    pub fn merge(&self, other: Option<&dyn HaplotypeProbabilities>) -> JResult<&Self> {
        self.inner.merge_as(self.model_class(), other)?;
        Ok(self)
    }
}
impl Deref for CappedHaplotypeProbabilities {
    type Target = Logs;
    fn deref(&self) -> &Logs {
        &self.inner
    }
}
impl LogModel for CappedHaplotypeProbabilities {
    fn log_state(&self) -> &Logs {
        &self.inner
    }
    fn copy_box(&self) -> JResult<Box<dyn HaplotypeProbabilities>> {
        Ok(Box::new(self.deepCopy()?))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::picard::fingerprint::{
        haplotype_block::HaplotypeBlock,
        haplotype_probabilities_from_genotype::HaplotypeProbabilitiesFromGenotype,
    };
    use std::{cell::RefCell, rc::Rc};

    #[test]
    fn only_construction_and_copy_apply_the_cap() {
        let h = Rc::new(RefCell::new(HaplotypeBlock::new(0.2)));
        let x = Logs::new(Some(h.clone()));
        x.setLogLikelihoods(Some(&[0., -3., -10.])).unwrap();
        let c = CappedHaplotypeProbabilities::new(Some(&x), -2.).unwrap();
        let span = |a: &dyn HaplotypeProbabilities| {
            let logs = *a.getLogLikelihoods().unwrap().borrow();
            logs[0] - logs[2]
        };
        assert_eq!(span(&c), 2.);
        let view: &dyn HaplotypeProbabilities = &c;
        let merged = view.merge(Some(&x)).unwrap();
        assert!(std::ptr::addr_eq(view, merged));
        assert_eq!(span(&c), 12.);
        assert_eq!(span(&c.deepCopy().unwrap()), 2.);
        assert_eq!(span(view.deepCopy().unwrap().as_ref()), 2.);
        let other = HaplotypeProbabilitiesFromGenotype::new(None, Some(h), 0.5, 0.1, 0.4);
        let err = c.merge(Some(&other)).err().unwrap();
        assert_eq!(err.class, "java.lang.IllegalArgumentException");
        assert!(
            err.message
                .unwrap()
                .to_string_lossy()
                .contains("class picard.fingerprint.CappedHaplotypeProbabilities")
        );
        assert_eq!(span(&c), 12.);
    }
}
