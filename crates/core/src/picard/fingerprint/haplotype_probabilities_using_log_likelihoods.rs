//! Port of `picard/fingerprint/HaplotypeProbabilitiesUsingLogLikelihoods.java` (owner: U-FP).
#![allow(non_snake_case)]
use super::{
    haplotype_probabilities::{
        Base, Genotype, HaplotypeProbabilities, NUM_GENOTYPES, SharedBlock, SharedTriple,
        equal_blocks, illegal_arg, null_arg,
    },
    snp::NativeSnp,
};
use crate::picard::util::math_util::{self as math, Log10};
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JResult};
use std::{
    any::Any,
    cell::{Cell, RefCell},
    rc::Rc,
};

use std::sync::LazyLock;

// Nonoverlapping high and low parts for range reduction. The residuals of
// ln(2), log2(10) and log10(e) are rounded after subtracting the high part.
#[derive(Clone, Copy)]
struct Wide(f64, f64);
impl Wide {
    const ZERO: Self = Self(0., 0.);
    const ONE: Self = Self(1., 0.);
    const LN2: Self = Self(std::f64::consts::LN_2, 2.3190468138462996e-17);
    const SCALE: Self = Self(std::f64::consts::LOG10_E, 1.098319650216765e-17);
    #[inline]
    fn parts(a: f64, b: f64) -> Self {
        let sum = a + b;
        let d = sum - a;
        Self(sum, (a - (sum - d)) + (b - d))
    }
    #[inline]
    fn plus(self, other: Self) -> Self {
        let pair = Self::parts(self.0, other.0);
        Self::parts(pair.0, (self.1 + other.1) + pair.1)
    }
    #[inline]
    fn mul(self, other: Self) -> Self {
        let p = self.0 * other.0;
        Self::parts(
            p,
            self.0.mul_add(other.0, -p) + (self.0 * other.1 + self.1 * other.0),
        )
    }
    #[inline]
    fn scale(self, b: f64) -> Self {
        let p = self.0 * b;
        Self::parts(p, self.0.mul_add(b, -p) + self.1 * b)
    }
    #[inline]
    fn div(self, b: f64) -> Self {
        let q = self.0 / b;
        Self::parts(q, ((-q).mul_add(b, self.0) + self.1) / b)
    }
    fn exp(self, terms: usize) -> Self {
        let mut total = Self::ONE;
        for k in (1..=terms).rev() {
            total = Self::ONE.plus(self.mul(total).div(k as f64));
        }
        total
    }
}
/// Use the odd series for 2*atanh((x-1)/(x+1)) where subtraction is exact.
/// Accurate low bits matter when the normalization is repeated per base.
pub(super) fn probability_log10(x: f64) -> f64 {
    if !(0.99..=1.01).contains(&x) {
        return Log10::get_log_value(x);
    }
    if x == 1.0 {
        return 0.;
    }
    let den = Wide::parts(x, 1.);
    let u = (x - 1.) / den.0;
    let z = Wide::parts(u, ((-u).mul_add(den.0, x - 1.) - u * den.1) / den.0);
    let z2 = z.mul(z);
    let mut total = Wide::ZERO;
    for k in (0..7).rev() {
        total = Wide::ONE.div((2 * k + 1) as f64).plus(total.mul(z2));
    }
    z.mul(total).mul(Wide::SCALE).0 * 2.
}
/// Expanding 2^r around a 1/256 grid keeps the residual close to zero.
/// Compute the grid values here, rather than embedding a platform-specific table.
/// The general reduction scheme is described in OpenJDK 17, CPU x86:
/// https://github.com/openjdk/jdk17u/blob/master/src/hotspot/cpu/x86/macroAssembler_x86_pow.cpp#L33-L57
/// The grid is calculated once from ln(2). Polynomial coefficients are
/// ln(2)^k/k! rounded to binary64, for k = 1 through 5. Powers in the
/// subnormal and overflow regions keep the platform's special-case handling.
pub(super) fn probability_pow10(x: f64) -> f64 {
    if x == 0. {
        return 1.;
    }
    if !(-307.0..=307.).contains(&x) {
        return 10.0_f64.powf(x);
    }
    static GRID: LazyLock<[Wide; 256]> =
        LazyLock::new(|| std::array::from_fn(|i| Wide::LN2.scale(i as f64 / 256.).exp(28)));
    // Retain 24 fractional bits in log2(10). This leaves room for
    // an exact product with up to 27 significant bits of the exponent.
    // Preserve the two reduction orders, since even a one-bit difference
    // in the remainder may change rounding at a half-way result.
    const HI: f64 = 3.321928083896637;
    const LO: f64 = 1.0990725384979695e-8;
    let large = x.abs() >= 64.;
    let shift = if large { 27 } else { 35 };
    let upper = f64::from_bits(x.to_bits() >> shift << shift);
    let leading = upper * HI;
    let tail = (x - upper) * HI;
    let k = (leading * 256.).round_ties_even() as i32;
    let residual = leading - f64::from(k) / 256.;
    let r = if large {
        residual + (tail + x * LO)
    } else {
        (residual + tail) + x * LO
    };
    let i = k.rem_euclid(256);
    let e = k.div_euclid(256);
    let Wide(a, b) = GRID[i as usize];
    let r2 = r * r;
    let linear = a * (r * std::f64::consts::LN_2) + b;
    let quadratic = a * (r2 * (0.24022650695910072 + r * 0.05550410866482158));
    let quartic = a * ((r2 * r2) * (0.009618129107628477 + r * 0.0013333558146428443));
    let value = a + ((linear + quartic) + quadratic);
    value * f64::from_bits(((e + 1023) as u64) << 52)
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
        let other = other.ok_or_else(|| null_arg(r#"Cannot invoke "picard.fingerprint.HaplotypeProbabilitiesUsingLogLikelihoods.getHaplotype()" because "other" is null"#))?;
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
        let h = self.getHaplotype().ok_or_else(|| null_arg(r#"Cannot invoke "picard.fingerprint.HaplotypeBlock.getFirstSnp()" because the return value of "picard.fingerprint.HaplotypeProbabilitiesUsingLogLikelihoods.getHaplotype()" is null"#))?;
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
        let other = other.ok_or_else(|| null_arg(r#"Cannot invoke "picard.fingerprint.HaplotypeProbabilities.getHaplotype()" because "other" is null"#))?;
        let rhs = other.getHaplotype();
        let lhs = lhs.ok_or_else(|| null_arg(r#"Cannot invoke "picard.fingerprint.HaplotypeBlock.equals(Object)" because the return value of "picard.fingerprint.HaplotypeProbabilitiesUsingLogLikelihoods.getHaplotype()" is null"#))?;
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
            return Err(illegal_arg(msg));
        }
        if !other.is_log_model() {
            return Err(illegal_arg(format!(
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
        let ll =
            ll.ok_or_else(|| null_arg(r#"Cannot read the array length because "ll" is null"#))?;
        if ll.len() != NUM_GENOTYPES {
            return Err(illegal_arg(format!(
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
