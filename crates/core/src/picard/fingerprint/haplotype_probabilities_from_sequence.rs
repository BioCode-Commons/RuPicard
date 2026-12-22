//! Port of `picard/fingerprint/HaplotypeProbabilitiesFromSequence.java` (owner: U-FP).

use super::{
    fingerprint::{Call, Fingerprint},
    fingerprint_checker::ReaderMap as HaplotypeMap,
    haplotype_probabilities::{Likelihood, log10, set_logs},
};
use crate::helpers::hts_wgs::caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_spi::functions;

#[derive(Default)]
pub(super) struct Observations {
    // Pairs of allele index (2 for other) and quality, in locus iterator order.
    pub bases: Vec<(usize, i32)>,
    counts: [i32; 2],
    logs: [f64; 3],
}

/// addToProbs normalizes after *every* base, including other alleles.
/// Work on the next observation of all independent cells in each batch.
pub(super) fn accumulate<T: Transport>(
    ch: &mut Channel<T>,
    cells: &mut [Observations],
) -> Result<(), Fault> {
    let caps = caps(ch)?;
    let mut active = (0..cells.len())
        .filter(|&i| !cells[i].bases.is_empty())
        .collect::<Vec<_>>();
    let mut depth = 0;
    while !active.is_empty() {
        let qualities = active
            .iter()
            .map(|&i| cells[i].bases[depth].1)
            .collect::<Vec<_>>();
        let errors = functions::error_probabilities(ch, &caps, &qualities)?.all()?;
        let mut probabilities = Vec::new();
        for (&i, error) in active.iter().zip(errors) {
            let cell = &mut cells[i];
            let allele = cell.bases[depth].0;
            if allele < 2 {
                cell.counts[allele] = cell.counts[allele].wrapping_add(1);
                for g in [0., 0.5, 1.] {
                    let alt = if allele == 0 { g } else { 1. - g };
                    probabilities.push((1. - alt) * (1. - error) + alt * error);
                }
            }
        }
        let deltas = log10(ch, &caps, &probabilities)?;
        let mut deltas = deltas.iter();
        let mut updated = Vec::with_capacity(active.len());
        for &i in &active {
            let mut ll = cells[i].logs;
            if cells[i].bases[depth].0 < 2 {
                for v in &mut ll {
                    *v += deltas
                        .next()
                        .ok_or_else(|| Fault::Internal("short observation batch".into()))?;
                }
            }
            updated.push(ll);
        }
        set_logs(ch, &caps, &mut updated)?;
        for (&i, ll) in active.iter().zip(updated) {
            cells[i].logs = ll;
        }
        depth += 1;
        active.retain(|&i| cells[i].bases.len() > depth);
    }
    Ok(())
}

pub(super) fn calls<'a>(map: &'a HaplotypeMap, cells: &[Observations]) -> Fingerprint<'a> {
    map.blocks
        .iter()
        .zip(cells)
        .map(|(block, cell)| {
            (
                block.key(),
                Call {
                    snp: block.first(),
                    maf: block.maf,
                    likelihood: Likelihood::Log(cell.logs),
                    counts: cell.counts,
                },
            )
        })
        .collect()
}

// Standalone API. The earlier reader adapter is still used by the legacy FingerprintChecker.
use super::haplotype_probabilities_using_log_likelihoods::probability_log10;
use super::{
    haplotype_probabilities::{
        Base, Genotype, HaplotypeProbabilities, SharedBlock, SharedTriple, equal_blocks,
        illegal_arg,
    },
    haplotype_probabilities_using_log_likelihoods::HaplotypeProbabilitiesUsingLogLikelihoods as Logs,
    snp::NativeSnp,
};
use ruhtsjdk::htsjdk::samtools::util::QualityUtil;
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::{cell::Cell, ops::Deref, rc::Rc};

pub struct HaplotypeProbabilitiesFromSequence {
    inner: Logs,
    pub(super) obs_allele1: Cell<i32>,
    pub(super) obs_allele2: Cell<i32>,
    pub(super) obs_allele_other: Cell<i32>,
}
#[allow(non_snake_case)]
impl HaplotypeProbabilitiesFromSequence {
    pub fn new(block: Option<SharedBlock>) -> Self {
        Self {
            inner: Logs::new(block),
            obs_allele1: Cell::default(),
            obs_allele2: Cell::default(),
            obs_allele_other: Cell::default(),
        }
    }
    pub fn copy_of(other: Option<&Self>) -> JResult<Self> {
        let inner = Logs::copy_of(other.map(|o| &o.inner))?;
        let other = other.expect("the superclass constructor rejects null");
        Ok(Self {
            inner,
            obs_allele1: other.obs_allele1.clone(),
            obs_allele2: other.obs_allele2.clone(),
            obs_allele_other: other.obs_allele_other.clone(),
        })
    }
    pub fn hasEvidence(&self) -> bool {
        self.inner.hasEvidence() || self.obs_allele1.get() > 0 || self.obs_allele2.get() > 0
    }

    pub fn addToProbs(&self, snp: Option<&NativeSnp>, base: u8, qual: i8) -> JResult<()> {
        self.assertSnpPartOfHaplotype(snp)?;
        let ll = self.inner.getLogLikelihoods();
        let error =
            QualityUtil::getErrorProbabilityFromPhredScore(i32::from(qual)).map_err(|e| {
                JavaException {
                    class: "java.lang.ArrayIndexOutOfBoundsException",
                    message: Some(e.into()),
                }
            })?;
        let snp = snp.expect("contains rejects null");
        let first = base == snp.getAllele1();
        if first || base == snp.getAllele2() {
            let count = if first {
                &self.obs_allele1
            } else {
                &self.obs_allele2
            };
            count.set(count.get().wrapping_add(1));
            let mut row = ll.borrow_mut();
            for g in Genotype::values() {
                let dosage = g.v as f64 / 2.0;
                let alt = if first { dosage } else { 1.0 - dosage };
                row[g.v] += probability_log10((1.0 - alt) * (1.0 - error) + alt * error);
            }
        } else {
            self.obs_allele_other
                .set(self.obs_allele_other.get().wrapping_add(1));
        }
        // Even an unrecognized base enters the normalization path.
        let values = *ll.borrow();
        self.inner.setLogLikelihoods(Some(&values))
    }
    pub fn merge(&self, other: Option<&dyn HaplotypeProbabilities>) -> JResult<&Self> {
        self.merge_for(self, other)?;
        Ok(self)
    }
    pub(super) fn merge_for(
        &self,
        owner: &dyn HaplotypeProbabilities,
        other: Option<&dyn HaplotypeProbabilities>,
    ) -> JResult<()> {
        // The parent mutates likelihoods before this narrower type check.
        self.inner
            .merge_with(owner.model_class(), || owner.getLogLikelihoods(), other)?;
        let other = other.expect("superclass merge rejected a null argument");
        let lhs = self
            .getHaplotype()
            .expect("superclass merge checked the block");
        let rhs = other.getHaplotype();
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
            return Err(illegal_arg(msg));
        }
        let Some([a, b, c]) = other.sequence_counts() else {
            return Err(illegal_arg(format!(
                "Can only merge() HaplotypeProbabilities of same class: Tried to merge a picard.fingerprint.{} with a picard.fingerprint.{}.",
                owner.model_class(),
                other.model_class()
            )));
        };
        self.obs_allele1.set(self.obs_allele1.get().wrapping_add(a));
        self.obs_allele2.set(self.obs_allele2.get().wrapping_add(b));
        self.obs_allele_other
            .set(self.obs_allele_other.get().wrapping_add(c));
        Ok(())
    }
    pub fn deepCopy(&self) -> JResult<Self> {
        Self::copy_of(Some(self))
    }
    pub fn getObsAllele1(&self) -> i32 {
        self.obs_allele1.get()
    }
    pub fn getObsAllele2(&self) -> i32 {
        self.obs_allele2.get()
    }
    pub fn getTotalObs(&self) -> i32 {
        self.getObsAllele1()
            .wrapping_add(self.getObsAllele2())
            .wrapping_add(self.obs_allele_other.get())
    }
    pub fn getFractionUnexpectedAlleleObs(&self) -> f64 {
        f64::from(self.obs_allele_other.get()) / f64::from(self.getTotalObs())
    }
}
impl Deref for HaplotypeProbabilitiesFromSequence {
    type Target = Logs;
    fn deref(&self) -> &Logs {
        &self.inner
    }
}
type SequenceModel = HaplotypeProbabilitiesFromSequence;
impl HaplotypeProbabilities for SequenceModel {
    fn base(&self) -> &Base {
        self.inner.base()
    }
    fn is_log_model(&self) -> bool {
        true
    }
    fn sequence_counts(&self) -> Option<[i32; 3]> {
        Some([
            self.obs_allele1.get(),
            self.obs_allele2.get(),
            self.obs_allele_other.get(),
        ])
    }
    fn getRepresentativeSnp(&self) -> JResult<Option<Rc<NativeSnp>>> {
        self.inner.getRepresentativeSnp()
    }
    fn getLikelihoods(&self) -> JResult<SharedTriple> {
        self.inner.getLikelihoods()
    }
    fn getLogLikelihoods(&self) -> JResult<SharedTriple> {
        Ok(self.inner.getLogLikelihoods())
    }
    fn getPosteriorProbabilities(&self) -> JResult<SharedTriple> {
        self.inner.getPosteriorProbabilities()
    }
    fn getLodMostProbableGenotype(&self) -> JResult<f64> {
        self.inner.getLodMostProbableGenotype()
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
        Ok(self.hasEvidence())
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
}

#[cfg(test)]
mod tests {
    use super::super::{
        haplotype_block::HaplotypeBlock,
        haplotype_probabilities_from_genotype_likelihoods::{
            HaplotypeProbabilitiesFromGenotypeLikelihoods as Calls, LogInput,
        },
    };
    use super::*;
    use ruhtsjdk::htsjdk::variant::variantcontext::Allele;
    use std::cell::RefCell;
    type Reads = HaplotypeProbabilitiesFromSequence;
    fn locus() -> (SharedBlock, Rc<NativeSnp>) {
        let h = Rc::new(RefCell::new(HaplotypeBlock::new(0.25)));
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
        h.borrow_mut().addSnp(Some(snp.clone())).unwrap();
        (h, snp)
    }
    #[test]
    fn trait_merge_retains_counts_and_identity() {
        let (h, s) = locus();
        let x = Reads::new(Some(h));
        assert!(x.getFractionUnexpectedAlleleObs().is_nan());
        x.addToProbs(Some(&s), b'A', 30).unwrap();
        x.addToProbs(Some(&s), b'N', 2).unwrap();
        let p: &dyn HaplotypeProbabilities = &x;
        let copy = p.deepCopy().unwrap();
        assert!(std::ptr::addr_eq(p, p.merge(Some(p)).unwrap()));
        assert_eq!(p.getTotalObs(), 4);
        assert_eq!(p.getObsAllele1(), 2);
        assert_eq!(x.getFractionUnexpectedAlleleObs(), 0.5);
        assert_eq!(copy.getTotalObs(), 2);
    }
    #[test]
    fn wrong_class_fails_after_log_merge() {
        let (h, _) = locus();
        let r = Reads::new(Some(h.clone()));
        let v = Calls::new(Some(h));
        v.setLogLikelihoods(Some(&[0., -2., -1.])).unwrap();
        assert!(r.merge(Some(&v)).is_err());
        assert!(r.hasEvidence());
        assert_eq!(r.getTotalObs(), 0);
    }
    #[test]
    fn reverse_alias_observes_the_first_mutation() {
        let (h, s) = locus();
        let x = Calls::new(Some(h));
        let p: &dyn HaplotypeProbabilities = &x;
        let a = Allele::create("A", false).unwrap();
        let c = Allele::create("C", true).unwrap();
        let ll = p.getLogLikelihoods().unwrap();
        *ll.borrow_mut() = [-2., -3., -1.];
        x.addToLogLikelihoods(
            Some(&s),
            Some(&[Some(&c), Some(&a)]),
            Some(LogInput::Shared(&ll)),
        )
        .unwrap();
        let expected = Calls::new(x.getHaplotype());
        expected.setLogLikelihoods(Some(&[-3., -6., -4.])).unwrap();
        assert_eq!(
            *ll.borrow(),
            *expected.getLogLikelihoods().unwrap().borrow()
        );
    }
}
