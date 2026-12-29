//! Port of `picard/fingerprint/HaplotypeProbabilitiesUsingLogLikelihoods.java` (owner: U-FP).
#![allow(non_snake_case)]
use super::{
    haplotype_probabilities::{
        Base, Genotype, HaplotypeProbabilities, NUM_GENOTYPES, SharedBlock, SharedTriple,
        equal_blocks,
    },
    snp::NativeSnp,
};
use crate::helpers::exceptions::{illegal_argument, null};
use crate::picard::util::math_util as math;
use rupicard_jdk::java::lang::{j_str::JStr, math as java_math, throwable::JResult};
use std::{
    any::Any,
    cell::{Cell, RefCell},
    rc::Rc,
};

/// `Math.log10(x)`.
pub(super) fn probability_log10(x: f64) -> f64 {
    java_math::log10(x)
}
/// `Math.pow(10, x)`.
pub(super) fn probability_pow10(x: f64) -> f64 {
    java_math::pow(10.0, x)
}

fn normalize_probability(logs: &[f64; NUM_GENOTYPES]) -> JResult<Vec<f64>> {
    let bump = 300.0 - math::max(logs.as_slice())?;
    let powers = logs.map(|x| probability_pow10(x + bump));
    let sum = math::sum(powers.as_slice())?;
    let high = math::MAX_PROB_BELOW_ONE;
    let low = (1.0 - high) / (NUM_GENOTYPES - 1) as f64;
    Ok(powers.iter().map(|x| (x / sum).clamp(low, high)).collect())
}

pub struct HaplotypeProbabilitiesUsingLogLikelihoods {
    inner: Base,
    loglikelihoods: SharedTriple,
    likelihoodsNeedUpdating: Cell<bool>,
    likelihoods: SharedTriple,
    posteriorProbabilities: SharedTriple,
    shiftedLogPosteriors: SharedTriple,
}

impl HaplotypeProbabilitiesUsingLogLikelihoods {
    pub fn new(block: Option<SharedBlock>) -> Self {
        Self {
            inner: Base::new(block),
            loglikelihoods: SharedTriple::default(),
            likelihoodsNeedUpdating: Cell::new(true),
            likelihoods: SharedTriple::default(),
            posteriorProbabilities: SharedTriple::default(),
            shiftedLogPosteriors: SharedTriple::default(),
        }
    }

    pub fn copy_of(other: Option<&Self>) -> JResult<Self> {
        let other = other.ok_or_else(|| null(r#"Cannot invoke "picard.fingerprint.HaplotypeProbabilitiesUsingLogLikelihoods.getHaplotype()" because "other" is null"#))?;
        // Copy even stale caches without calling any lazy getters.
        let copy = |x: &SharedTriple| Rc::new(RefCell::new(*x.borrow()));
        Ok(Self {
            inner: Base::new(other.getHaplotype()),
            loglikelihoods: copy(&other.loglikelihoods),
            likelihoods: copy(&other.likelihoods),
            posteriorProbabilities: copy(&other.posteriorProbabilities),
            shiftedLogPosteriors: copy(&other.shiftedLogPosteriors),
            likelihoodsNeedUpdating: other.likelihoodsNeedUpdating.clone(),
        })
    }

    pub fn getRepresentativeSnp(&self) -> JResult<Option<Rc<NativeSnp>>> {
        let h = self.getHaplotype().ok_or_else(|| null(r#"Cannot invoke "picard.fingerprint.HaplotypeBlock.getFirstSnp()" because the return value of "picard.fingerprint.HaplotypeProbabilitiesUsingLogLikelihoods.getHaplotype()" is null"#))?;
        Ok(h.borrow().getFirstSnp())
    }

    pub fn hasEvidence(&self) -> bool {
        self.getLogLikelihoods().borrow().iter().any(|&d| d != 0.0)
    }

    pub fn merge(&self, other: Option<&dyn HaplotypeProbabilities>) -> JResult<&Self> {
        self.merge_as(self.model_class(), other)?;
        Ok(self)
    }

    pub(super) fn merge_as(
        &self,
        class: &str,
        other: Option<&dyn HaplotypeProbabilities>,
    ) -> JResult<()> {
        self.merge_with(class, || Ok(self.getLogLikelihoods()), other)
    }
    pub(super) fn merge_with(
        &self,
        class: &str,
        receiver_logs: impl FnOnce() -> JResult<SharedTriple>,
        other: Option<&dyn HaplotypeProbabilities>,
    ) -> JResult<()> {
        let lhs = self.getHaplotype();
        let other = other.ok_or_else(|| null(r#"Cannot invoke "picard.fingerprint.HaplotypeProbabilities.getHaplotype()" because "other" is null"#))?;
        let rhs = other.getHaplotype();
        let lhs = lhs.ok_or_else(|| null(r#"Cannot invoke "picard.fingerprint.HaplotypeBlock.equals(Object)" because the return value of "picard.fingerprint.HaplotypeProbabilitiesUsingLogLikelihoods.getHaplotype()" is null"#))?;
        if !equal_blocks(&lhs, rhs.as_ref())? {
            let mut msg =
                JStr::from("Mismatched haplotypes in call to HaplotypeProbabilities.merge(): ");
            msg.push_jstr(&lhs.borrow().toString());
            msg.push_str(", ");
            if let Some(rhs) = rhs {
                msg.push_jstr(&rhs.borrow().toString());
            } else {
                msg.push_str("null");
            }
            return Err(illegal_argument(msg));
        }
        if !other.is_log_model() {
            return Err(illegal_argument(format!(
                "Can only merge HaplotypeProbabilities of same class. Found class picard.fingerprint.{class} and class picard.fingerprint.{}",
                other.model_class()
            )));
        }
        // End both borrows before writing: self-merge is valid.
        let sum = math::sum_arrays(
            receiver_logs()?.borrow().as_slice(),
            other.getLogLikelihoods()?.borrow().as_slice(),
        )?;
        self.setLogLikelihoods(Some(&sum))
    }

    pub fn getPosteriorProbabilities0(&self) -> JResult<Vec<f64>> {
        normalize_probability(&self.getShiftedLogPosterior0()?)
    }

    pub fn getPosteriorProbabilities(&self) -> JResult<SharedTriple> {
        self.updateDependentValues()?;
        Ok(self.posteriorProbabilities.clone())
    }

    fn getShiftedLogPosterior0(&self) -> JResult<[f64; NUM_GENOTYPES]> {
        let ll = self.getLogLikelihoods();
        let mut shifted = [0.0; NUM_GENOTYPES];
        let prior = self.getPriorProbablities()?;
        let (ll, prior) = (ll.borrow(), prior.borrow());
        for g in Genotype::values() {
            shifted[g.v] = ll[g.v] + probability_log10(prior[g.v]);
        }
        Ok(shifted)
    }

    fn getShiftedLogPosterior(&self) -> JResult<SharedTriple> {
        self.updateDependentValues()?;
        Ok(self.shiftedLogPosteriors.clone())
    }

    pub fn getLikelihoods(&self) -> JResult<SharedTriple> {
        self.updateDependentValues()?;
        Ok(self.likelihoods.clone())
    }

    pub fn getLikelihoods0(&self) -> JResult<Vec<f64>> {
        normalize_probability(&self.loglikelihoods.borrow())
    }

    pub fn getLogLikelihoods(&self) -> SharedTriple {
        self.loglikelihoods.clone()
    }

    pub fn setLogLikelihoods(&self, ll: Option<&[f64]>) -> JResult<()> {
        self.set_logs_with(ll, || Ok(()))
    }
    pub(super) fn set_logs_with(
        &self,
        ll: Option<&[f64]>,
        before_shift: impl FnOnce() -> JResult<()>,
    ) -> JResult<()> {
        let ll = ll.ok_or_else(|| null(r#"Cannot read the array length because "ll" is null"#))?;
        if ll.len() != NUM_GENOTYPES {
            return Err(illegal_argument(format!(
                "logLikelihood must have length {NUM_GENOTYPES}, found {}",
                ll.len()
            )));
        }
        let maxRemoved = math::subtract_max(ll)?;
        // After removing the maximum at least one finite entry is zero.
        // Preserve MathUtil's underflow check if non-finite input intervenes.
        let powers: Vec<_> = if math::max(maxRemoved.as_slice())? < -300.0 {
            math::get_probability_from_log(maxRemoved.as_slice())?
        } else {
            maxRemoved.iter().copied().map(probability_pow10).collect()
        };
        let sum = math::sum(powers.as_slice())?;
        let normalized = math::sum_scalar(maxRemoved.as_slice(), -probability_log10(sum))?;
        self.loglikelihoods
            .borrow_mut()
            .copy_from_slice(&normalized);
        self.likelihoodsNeedUpdating.set(true);
        self.update_dependent_with(before_shift)
    }

    pub fn getLodMostProbableGenotype(&self) -> JResult<f64> {
        let logs = self.getShiftedLogPosterior()?;
        let mut biggest = -f64::MAX;
        let mut second = biggest;
        for prob in *logs.borrow() {
            if prob > biggest {
                second = biggest;
                biggest = prob;
                continue;
            }
            if prob > second {
                second = prob;
            }
        }
        Ok(biggest - second)
    }

    fn updateDependentValues(&self) -> JResult<()> {
        self.update_dependent_with(|| Ok(()))
    }
    pub(super) fn update_dependent_with(
        &self,
        before_shift: impl FnOnce() -> JResult<()>,
    ) -> JResult<()> {
        if self.likelihoodsNeedUpdating.get() {
            let values = self.getLikelihoods0()?;
            self.likelihoods.borrow_mut().copy_from_slice(&values);
            // getShiftedLogPosterior0 is the first call to the virtual
            // getLogLikelihoods. A subclass can update its map here.
            before_shift()?;
            let shifted = self.getShiftedLogPosterior0()?;
            *self.shiftedLogPosteriors.borrow_mut() = shifted;
            let post = self.getPosteriorProbabilities0()?;
            self.posteriorProbabilities
                .borrow_mut()
                .copy_from_slice(&post);
            self.likelihoodsNeedUpdating.set(false);
        }
        Ok(())
    }
}

// All log-based models expose exactly the same mutable arrays through
// HaplotypeProbabilities. Keep the receiver's identity across a merge.
pub(super) trait LogModel: Any {
    fn log_state(&self) -> &HaplotypeProbabilitiesUsingLogLikelihoods;
    fn copy_box(&self) -> JResult<Box<dyn HaplotypeProbabilities>>;
}
impl LogModel for HaplotypeProbabilitiesUsingLogLikelihoods {
    fn log_state(&self) -> &Self {
        self
    }
    fn copy_box(&self) -> JResult<Box<dyn HaplotypeProbabilities>> {
        Ok(Box::new(Self::copy_of(Some(self))?))
    }
}
impl<T: LogModel> HaplotypeProbabilities for T {
    fn base(&self) -> &Base {
        &self.log_state().inner
    }
    fn is_log_model(&self) -> bool {
        true
    }
    fn getRepresentativeSnp(&self) -> JResult<Option<Rc<NativeSnp>>> {
        self.log_state().getRepresentativeSnp()
    }
    fn getLikelihoods(&self) -> JResult<SharedTriple> {
        self.log_state().getLikelihoods()
    }
    fn getLogLikelihoods(&self) -> JResult<SharedTriple> {
        Ok(self.log_state().getLogLikelihoods())
    }
    fn getPosteriorProbabilities(&self) -> JResult<SharedTriple> {
        self.log_state().getPosteriorProbabilities()
    }
    fn hasEvidence(&self) -> JResult<bool> {
        Ok(self.log_state().hasEvidence())
    }
    fn getLodMostProbableGenotype(&self) -> JResult<f64> {
        self.log_state().getLodMostProbableGenotype()
    }
    fn merge(
        &self,
        other: Option<&dyn HaplotypeProbabilities>,
    ) -> JResult<&dyn HaplotypeProbabilities> {
        self.log_state().merge_as(self.model_class(), other)?;
        Ok(self)
    }
    fn deepCopy(&self) -> JResult<Box<dyn HaplotypeProbabilities>> {
        self.copy_box()
    }
}

#[cfg(test)]
impl HaplotypeProbabilitiesUsingLogLikelihoods {
    /// All fields but the block, once the values that depend on the logarithms are there
    pub(super) fn state(&self) -> String {
        let updated = self.updateDependentValues().is_ok();
        let Self {
            inner: _,
            loglikelihoods,
            likelihoodsNeedUpdating,
            likelihoods,
            posteriorProbabilities,
            shiftedLogPosteriors,
        } = self;
        format!(
            "{updated} {loglikelihoods:?} {likelihoodsNeedUpdating:?} {likelihoods:?} {posteriorProbabilities:?} {shiftedLogPosteriors:?}"
        )
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::picard::fingerprint::haplotype_block::HaplotypeBlock;

    type Logs = HaplotypeProbabilitiesUsingLogLikelihoods;
    fn fresh() -> Logs {
        Logs::new(Some(Rc::new(RefCell::new(HaplotypeBlock::new(0.5)))))
    }

    #[test]
    fn getters_and_copy_retain_dirty_and_clean_state() {
        let a = fresh();
        assert!(!a.hasEvidence());
        let b = Logs::copy_of(Some(&a)).unwrap();
        b.getLogLikelihoods().borrow_mut()[0] = 10.0;
        assert!(b.getLikelihoods().unwrap().borrow()[0] > 0.999);
        assert!(!a.hasEvidence());
        let view: &dyn HaplotypeProbabilities = &a;
        let posterior = view.getPosteriorProbabilities().unwrap();
        let logs = view.getLogLikelihoods().unwrap();
        logs.borrow_mut()[2] = 1.0;
        posterior.borrow_mut()[0] = -3.0;
        let c = Logs::copy_of(Some(&a)).unwrap();
        assert!(a.hasEvidence());
        assert_eq!(c.getPosteriorProbabilities().unwrap().borrow()[0], -3.0);
        assert_ne!(a.getPosteriorProbabilities0().unwrap()[0], -3.0);
        let likelihoods = view.getLikelihoods().unwrap();
        a.setLogLikelihoods(Some(&[0., -1., -2.])).unwrap();
        assert!(Rc::ptr_eq(&logs, &a.getLogLikelihoods()));
        assert!(Rc::ptr_eq(
            &posterior,
            &a.getPosteriorProbabilities().unwrap()
        ));
        assert!(Rc::ptr_eq(&likelihoods, &a.getLikelihoods().unwrap()));
        assert!(posterior.borrow()[0] > 0.8);
        assert_eq!(c.getPosteriorProbabilities().unwrap().borrow()[0], -3.0);
        assert!(!Rc::ptr_eq(&logs, &c.getLogLikelihoods()));
        assert!(Rc::ptr_eq(
            &a.getHaplotype().unwrap(),
            &c.getHaplotype().unwrap()
        ));
    }

    #[test]
    fn null_and_length_errors_propagate_through_parent() {
        let a = Logs::new(None);
        let view: &dyn HaplotypeProbabilities = &a;
        assert_eq!(
            a.setLogLikelihoods(Some(&[1., 2.])).unwrap_err().class,
            "java.lang.IllegalArgumentException"
        );
        assert_eq!(
            a.setLogLikelihoods(None).unwrap_err().class,
            "java.lang.NullPointerException"
        );
        assert!(!a.hasEvidence());
        assert!(a.setLogLikelihoods(Some(&[0., -1., -2.])).is_err());
        assert!(a.hasEvidence());
        assert!(view.getRepresentativeSnp().is_err());
        assert!(view.getLikelihoods().is_err());
        assert!(view.getPosteriorLikelihoods().is_err());
        assert!(view.getPosteriorProbabilities().is_err());
        assert!(view.getLodMostProbableGenotype().is_err());
    }

    #[test]
    fn stale_cache_and_self_merge_follow_java() {
        let a = fresh();
        a.setLogLikelihoods(Some(&[-1., 0., -1.])).unwrap();
        let before = a.getLodMostProbableGenotype().unwrap();
        a.getPriorProbablities().unwrap().borrow_mut().fill(0.);
        assert_eq!(before, a.getLodMostProbableGenotype().unwrap());
        let id = a.merge(Some(&a)).unwrap();
        assert!(std::ptr::eq(id, &a));
        assert_eq!(a.getLodMostProbableGenotype().unwrap(), 0.0);
        assert_eq!(
            a.getLogLikelihoods().borrow()[1] - a.getLogLikelihoods().borrow()[0],
            2.0
        );
    }
}
