//! Port of `picard/fingerprint/HaplotypeProbabilities.java` (owner: U-FP).

//! Fingerprint likelihoods in AA, Aa, aa order. The order of operations
//! follows HaplotypeProbabilitiesUsingLogLikelihoods and picard.util.MathUtil.
use rupicard_boundary::{
    batch::Caps,
    channel::{Channel, Fault, Transport},
};

pub(super) type Triple = [f64; 3];

#[derive(Clone, Copy)]
pub(super) enum Likelihood {
    Genotype(Triple),
    Log(Triple),
}

pub(super) struct Probabilities {
    pub likelihood: Triple,
    pub best: usize,
    pub lod: f64,
    pub evidence: bool,
}

pub(super) fn prior(maf: f64) -> Triple {
    let major = 1.0 - maf;
    [major * major, major * maf * 2.0, maf * maf]
}

fn max(row: Triple) -> f64 {
    row.into_iter().fold(f64::NEG_INFINITY, f64::max)
}

pub(super) fn sum(row: Triple) -> f64 {
    (0.0 + row[0] + row[1]) + row[2]
}

pub(super) fn multiply(a: Triple, b: Triple) -> Triple {
    std::array::from_fn(|i| a[i] * b[i])
}

fn normalize(values: Triple) -> Triple {
    const MAX: f64 = 0.9999999999999999;
    let total = sum(values);
    values.map(|p| (p / total).clamp((1.0 - MAX) / 2.0, MAX))
}

fn biggest_two(values: Triple, initial: f64) -> [f64; 2] {
    let mut best = [initial; 2];
    for x in values {
        if x > best[0] {
            best = [x, best[0]];
        } else if x > best[1] {
            best[1] = x;
        }
    }
    best
}

pub(super) fn log10<T: Transport>(
    _ch: &mut Channel<T>,
    _caps: &Caps,
    x: &[f64],
) -> Result<Vec<f64>, Fault> {
    Ok(x.iter().copied().map(Log10::get_log_value).collect())
}

/// setLogLikelihoods. Each row must be independent of the others in
/// this batch. In particular, never combine successive base observations.
pub(super) fn set_logs<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    rows: &mut [Triple],
) -> Result<(), Fault> {
    for row in rows.iter_mut() {
        let largest = max(*row);
        *row = row.map(|x| x - largest);
    }
    let powers = base_ten(rows.as_flattened());
    let sums = powers
        .as_chunks::<3>()
        .0
        .iter()
        .map(|p| sum([p[0], p[1], p[2]]))
        .collect::<Vec<_>>();
    for (row, d) in rows.iter_mut().zip(log10(ch, caps, &sums)?) {
        *row = row.map(|x| x - d);
    }
    Ok(())
}

/// pNormalizeLogProbability uses the +300 shift *after* setLogLikelihoods.
/// GT-only calls instead use pNormalizeVector and log10 of the top two.
pub(super) fn evaluate<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    rows: &[(Likelihood, Triple)],
) -> Result<Vec<Probabilities>, Fault> {
    let priors = rows
        .iter()
        .filter_map(|&(ll, p)| matches!(ll, Likelihood::Log(_)).then_some(p))
        .collect::<Vec<_>>();
    let logs = log10(ch, caps, priors.as_flattened())?;
    let mut logs = logs.as_chunks::<3>().0.iter();
    let mut powers = Vec::new();
    let mut ratios = Vec::new();
    let mut result = Vec::new();
    for &(ll, p) in rows {
        let (likelihood, lod, evidence) = match ll {
            Likelihood::Genotype(values) => {
                let posterior = normalize(multiply(values, p));
                ratios.extend(biggest_two(posterior, 0.0));
                (values, 0.0, true)
            }
            Likelihood::Log(values) => {
                let lp = logs
                    .next()
                    .ok_or_else(|| Fault::Internal("short prior batch".into()))?;
                let shifted = std::array::from_fn(|i| values[i] + lp[i]);
                for row in [values, shifted] {
                    let bump = 300.0 - max(row);
                    powers.extend(row.map(|x| x + bump));
                }
                let [best, second] = biggest_two(shifted, -f64::MAX);
                ([0.0; 3], best - second, values.iter().any(|&v| v != 0.0))
            }
        };
        result.push(Probabilities {
            likelihood,
            lod,
            evidence,
            best: 0,
        });
    }
    let probabilities = base_ten(&powers);
    let mut probabilities = probabilities.as_chunks::<6>().0.iter();
    let scores = log10(ch, caps, &ratios)?;
    let mut scores = scores.as_chunks::<2>().0.iter();
    for (&(ll, p), result) in rows.iter().zip(&mut result) {
        let [a, b, c] = match ll {
            Likelihood::Log(_) => {
                let x = probabilities
                    .next()
                    .ok_or_else(|| Fault::Internal("short likelihood batch".into()))?;
                result.likelihood = normalize([x[0], x[1], x[2]]);
                normalize([x[3], x[4], x[5]])
            }
            Likelihood::Genotype(values) => {
                let x = scores
                    .next()
                    .ok_or_else(|| Fault::Internal("short LOD batch".into()))?;
                result.lod = x[0] - x[1];
                normalize(multiply(values, p))
            }
        };
        result.best = if a > b && a > c {
            0
        } else if b > c {
            1
        } else {
            2
        };
    }
    Ok(result)
}

fn base_ten(exponents: &[f64]) -> Vec<f64> {
    exponents
        .iter()
        .map(|&value| math::LOG_10_MATH.get_non_log_value(value))
        .collect()
}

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
