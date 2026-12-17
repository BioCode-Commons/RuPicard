//! Port of `picard/vcf/MendelianViolations/MendelianViolationDetector.java` (owner: T28).

use super::mendelian_violation_metrics::{Counts, Violation};
use crate::helpers::hts_records::exception;
use crate::helpers::hts_vcf::unmapped;
use crate::picard::pedigree::{ped_file::Trio, sex::Sex};
use ruhtsjdk::htsjdk::variant::variantcontext::{Genotype, VariantContext};
use rupicard_boundary::channel::{Channel, Fault, Transport};

pub(super) struct Detector {
    pub skip: Vec<String>,
    pub male: Vec<String>,
    pub female: Vec<String>,
    pub par: Vec<(String, i32, i32)>,
    pub min_gq: i32,
    pub min_dp: i32,
    pub min_het: f64,
    pub families: Vec<(Trio, Counts)>,
}

impl Detector {
    pub fn accumulate<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        vc: &VariantContext,
    ) -> Result<(), Fault> {
        let chr = vc.getContig();
        if vc.isFiltered() || !vc.isVariant() || self.skip.iter().any(|s| s == chr) {
            return Ok(());
        }
        let y = self.male.iter().any(|s| s == chr);
        let x_non_par = self.female.iter().any(|s| s == chr)
            && !self
                .par
                .iter()
                .any(|(c, lo, hi)| c == chr && (*lo..=*hi).contains(&vc.getStart()));
        for (trio, counts) in &mut self.families {
            let get = |sample: &str| -> Result<&Genotype, Fault> {
                vc.getGenotype(sample)
                    .map_err(unmapped)?
                    .map(|g| g.as_ref())
                    .ok_or_else(|| Fault::Internal(format!("missing genotype for {sample}")))
            };
            let (m, f, k) = (get(&trio.mother)?, get(&trio.father)?, get(&trio.child)?);
            let calls = [m, f, k];
            // The allele count is local to the trio, always including REF.
            let reference = vc.getReference();
            let mut alt = None;
            if reference.length() != 1
                || reference.isSymbolic()
                || calls.iter().any(|gt| gt.isHetNonRef())
                || calls.iter().flat_map(|gt| gt.getAlleles()).any(|a| {
                    a.length() != 1
                        || a.isSymbolic()
                        || (a != reference && *alt.get_or_insert(a) != a)
                })
                || !calls.iter().any(|g| g.isCalled() && !g.isHomRef())
            {
                continue;
            }
            if k.isHet() {
                let Some(ad) = k.getAD() else { continue };
                let mut depth = |i: usize| {
                    let index = vc.getAlleleIndex(&k.getAlleles()[i]);
                    ad.get(index as usize).copied().ok_or_else(|| {
                        exception(
                            ch,
                            "java.lang.ArrayIndexOutOfBoundsException",
                            Some(format!(
                                "Index {index} out of bounds for length {}",
                                ad.len()
                            )),
                        )
                    })
                };
                let (a, b) = (depth(0)?, depth(1)?);
                if f64::from(a.min(b)) / f64::from(a.wrapping_add(b)) < self.min_het {
                    continue;
                }
            }
            let parent = if y {
                if trio.sex != Sex::Male {
                    continue;
                }
                Some(f)
            } else if x_non_par && trio.sex == Sex::Male {
                Some(m)
            } else {
                None
            };
            let poor = |g: &Genotype| g.isNoCall() || g.getGQ() < self.min_gq;
            if parent.map_or_else(|| poor(m) || poor(f), poor) || k.isNoCall() {
                continue;
            }
            let denovo = m.isHomRef() && f.isHomRef() && !k.isHomRef();
            let quality = if denovo {
                *k.getPL()
                    .and_then(|pl| pl.first())
                    .ok_or_else(|| exception(ch,"java.lang.NullPointerException",Some(r#"Cannot load from int array because the return value of "htsjdk.variant.variantcontext.Genotype.getPL()" is null"#.into())))?
            } else {
                k.getGQ()
            };
            let shallow = |g: &Genotype| g.getDP() < self.min_dp;
            if quality < self.min_gq
                || shallow(k)
                || parent.map_or_else(|| shallow(m) || shallow(f), shallow)
            {
                continue;
            }
            // A heterozygous haploid call counts as a site but not a violation.
            counts.sites = counts.sites.wrapping_add(1);
            if let Some(p) = parent {
                if !k.isHet() && !p.getAlleles().contains(k.getAllele(0).map_err(unmapped)?) {
                    counts.record(if k.isHomRef() {
                        Violation::HaploidOther
                    } else {
                        Violation::HaploidDenovo
                    });
                }
                continue;
            }
            let (first, second) = (
                k.getAllele(0).map_err(unmapped)?,
                k.getAllele(1).map_err(|_| {
                    exception(
                        ch,
                        "java.lang.IndexOutOfBoundsException",
                        Some("Index 1 out of bounds for length 1".into()),
                    )
                })?,
            );
            if (m.getAlleles().contains(first) && f.getAlleles().contains(second))
                || (f.getAlleles().contains(first) && m.getAlleles().contains(second))
            {
                continue;
            }
            counts.record(if denovo {
                Violation::DiploidDenovo
            } else if m.isHomVar() && f.isHomVar() && k.isHet() {
                Violation::HomVarHomVarHet
            } else if k.isHom()
                && ((m.isHomRef() && f.isHomVar()) || (m.isHomVar() && f.isHomRef()))
            {
                Violation::HomRefHomVarHom
            } else if k.isHom() && ((m.isHom() && f.isHet()) || (m.isHet() && f.isHom())) {
                Violation::HomHetHom
            } else {
                Violation::Other
            });
        }
        Ok(())
    }
}
