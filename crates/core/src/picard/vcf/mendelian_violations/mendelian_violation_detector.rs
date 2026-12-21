//! Port of picard/vcf/MendelianViolations/MendelianViolationDetector.java (owner T28).
// Copyright (c) 2016 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

use super::{
    mendelian_violation_metrics::MendelianViolationMetrics,
    mendelian_violations_by_family::MendelianViolationsByFamily,
};
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    pedigree::sex::Sex,
    vcf::{
        accumulate_variant_calling_metrics::SampleMap, processor::variant_processor::Accumulator,
    },
};
use ruhtsjdk::htsjdk::{
    samtools::util::{CollectionUtil, Interval, ProgressLogger},
    variant::{
        variantcontext::{Genotype, VariantContext, VariantContextBuilder},
        vcf::VCFConstants,
    },
};
use std::{
    collections::HashSet,
    sync::{Arc, Mutex, PoisonError},
};

pub struct MendelianViolationDetector {
    skip_chroms: HashSet<String>,
    male_chroms: HashSet<String>,
    female_chroms: HashSet<String>,
    min_het_fraction: f64,
    min_gq: i32,
    min_dp: i32,
    trios: Vec<MendelianViolationMetrics>,
    par_intervals: Vec<Interval>,
    logger: Arc<Mutex<ProgressLogger>>,
    family_to_violations: MendelianViolationsByFamily,
}

impl MendelianViolationDetector {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        skip_chroms: HashSet<String>,
        male_chroms: HashSet<String>,
        female_chroms: HashSet<String>,
        min_het_fraction: f64,
        min_gq: i32,
        min_dp: i32,
        trios: Vec<MendelianViolationMetrics>,
        par_intervals: Vec<Interval>,
        logger: Arc<Mutex<ProgressLogger>>,
    ) -> Self {
        Self {
            skip_chroms,
            male_chroms,
            female_chroms,
            min_het_fraction,
            min_gq,
            min_dp,
            trios,
            par_intervals,
            logger,
            family_to_violations: MendelianViolationsByFamily::new(),
        }
    }
}

#[allow(non_camel_case_types)]
#[derive(Debug, Copy, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(u8)]
pub enum MendelianViolation {
    Diploid_Denovo,
    HomVar_HomVar_Het,
    HomRef_HomVar_Hom,
    Hom_Het_Hom,
    Haploid_Denovo,
    Haploid_Other,
    Other,
}

impl MendelianViolation {
    pub const ALL: [Self; 7] = [
        Self::Diploid_Denovo,
        Self::HomVar_HomVar_Het,
        Self::HomRef_HomVar_Hom,
        Self::Hom_Het_Hom,
        Self::Haploid_Denovo,
        Self::Haploid_Other,
        Self::Other,
    ];

    pub const fn name(self) -> &'static str {
        match self {
            Self::Diploid_Denovo => "Diploid_Denovo",
            Self::HomVar_HomVar_Het => "HomVar_HomVar_Het",
            Self::HomRef_HomVar_Hom => "HomRef_HomVar_Hom",
            Self::Hom_Het_Hom => "Hom_Het_Hom",
            Self::Haploid_Denovo => "Haploid_Denovo",
            Self::Haploid_Other => "Haploid_Other",
            Self::Other => "Other",
        }
    }

    pub const fn ordinal(self) -> i32 {
        self as i32
    }

    // The Java enum constructor stores one description per ordinal.
    const DESCRIPTIONS: [&'static str; Self::ALL.len()] = [
        Self::initDescription("Parents are both Homozygous Ref and offspring is Heterozygous."),
        Self::initDescription("Parents are both Homozygous Variant and offspring is Heterozygous."),
        Self::initDescription(
            "One parent is Homozygous Ref, the other Homozygous Variant and the offspring is Homozygous.",
        ),
        Self::initDescription(
            "One parent is Homozygous (Ref or Var), the other is Heterozygous and the offspring is incompatibly Homozygous.",
        ),
        Self::initDescription(
            "Offspring variant genotype is expected to be haploid and does not match an expected parental allele.",
        ),
        Self::initDescription(
            "Offspring reference genotype is expected to be haploid and does not match an expected parental allele.",
        ),
        Self::initDescription("Other unclassified violation of allele transmission."),
    ];

    const fn initDescription(description: &'static str) -> &'static str {
        description
    }

    pub const fn getDescription(self) -> &'static str {
        Self::DESCRIPTIONS[self as usize]
    }
}

impl MendelianViolationDetector {
    pub const MENDELIAN_VIOLATION_KEY: &'static str = "MV";
    pub const ORIGINAL_AC: &'static str = "AC_Orig";
    pub const ORIGINAL_AF: &'static str = "AF_Orig";
    pub const ORIGINAL_AN: &'static str = "AN_Orig";
}

impl Accumulator<DetectorResult> for MendelianViolationDetector {
    fn accumulate(&mut self, ctx: VariantContext) -> NativeResult<()> {
        use MendelianViolation as MV;

        let chrom = ctx.getContig();
        let pos = ctx.getStart();
        self.logger
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .recordPosition(Some(chrom), pos);
        if ctx.isFiltered() || !ctx.isVariant() || self.skip_chroms.contains(chrom) {
            return Ok(());
        }

        'trios: for trio in &mut self.trios {
            let sample_names = [
                trio.MOTHER.as_deref(),
                trio.FATHER.as_deref(),
                trio.OFFSPRING.as_deref(),
            ];
            let get = |name: Option<&str>| {
                ctx.getGenotype(name)
                    .map(|gt| gt.map(Arc::as_ref))
                    .map_err(|e| format!("{}: {e}", e.className()))
            };
            let calls = [
                get(sample_names[0])?,
                get(sample_names[1])?,
                get(sample_names[2])?,
            ];
            let reference = ctx.getReference();
            for gt in calls {
                let gt = gt.ok_or("java.lang.NullPointerException: Cannot invoke \"htsjdk.variant.variantcontext.Genotype.isHetNonRef()\" because \"gt\" is null")?;
                if gt.isHetNonRef()
                    || std::iter::once(reference)
                        .chain(gt.getAlleles())
                        .any(|a| a.length() != 1 || a.isSymbolic())
                {
                    continue 'trios;
                }
            }
            let [mom, dad, kid] = calls.map(|gt| gt.expect("checked trio genotype"));

            // Count alleles within this trio and always include the site
            // reference. Other samples can have different alternate alleles.
            let mut alt = None;
            for a in [mom, dad, kid].into_iter().flat_map(Genotype::getAlleles) {
                if a != reference && *alt.get_or_insert(a) != a {
                    continue 'trios;
                }
            }
            if !Self::isVariant(&[mom, dad, kid]) {
                continue;
            }
            if kid.isHet() {
                let Some(ad) = kid.getAD() else {
                    continue;
                };
                // The original stream indexes every allele, even when only
                // the first two depths enter the fraction.
                let mut first = [0; 2];
                for (i, a) in kid.getAlleles().iter().enumerate() {
                    let index = ctx.getAlleleIndex(a);
                    let depth = *ad.get(index as usize).ok_or_else(|| format!(
                        "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}",ad.len()
                    ))?;
                    if let Some(slot) = first.get_mut(i) {
                        *slot = depth;
                    }
                }
                let [a, b] = first;
                let fraction = f64::from(a.min(b)) / f64::from(a.wrapping_add(b));
                if fraction < self.min_het_fraction {
                    continue;
                }
            }

            // For X, Unknown is diploid. NotReported follows the same
            // out-of-PAR path as Male. Y then overrides the X decision.
            let mut parent = None;
            if self.female_chroms.contains(chrom)
                && !matches!(trio.OFFSPRING_SEX, Some(Sex::Unknown | Sex::Female))
                && !Self::isInPseudoAutosomalRegion(&self.par_intervals, chrom, pos)?
            {
                parent = Some(mom);
            }
            if self.male_chroms.contains(chrom) {
                if trio.OFFSPRING_SEX != Some(Sex::Male) {
                    continue;
                }
                parent = Some(dad);
            }

            let poor = |g: &Genotype| g.isNoCall() || g.getGQ() < self.min_gq;
            if parent.map_or_else(|| poor(mom) || poor(dad), poor) || kid.isNoCall() {
                continue;
            }
            let denovo = mom.isHomRef() && dad.isHomRef() && !kid.isHomRef();
            let quality = if denovo {
                let pl = kid.getPL().ok_or("java.lang.NullPointerException: Cannot load from int array because the return value of \"htsjdk.variant.variantcontext.Genotype.getPL()\" is null")?;
                *pl.first().ok_or(
                    "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0",
                )?
            } else {
                kid.getGQ()
            };
            let shallow = |g: &Genotype| g.getDP() < self.min_dp;
            if quality < self.min_gq
                || shallow(kid)
                || parent.map_or_else(|| shallow(mom) || shallow(dad), shallow)
            {
                continue;
            }

            trio.NUM_VARIANT_SITES = trio.NUM_VARIANT_SITES.wrapping_add(1);
            let (violation, count) = if let Some(parent) = parent {
                // A heterozygous haploid call still contributes a site.
                if kid.isHet()
                    || parent.getAlleles().contains(
                        kid.getAllele(0)
                            .map_err(|e| format!("{}: {e}", e.className()))?,
                    )
                {
                    continue;
                }
                if kid.isHomRef() {
                    (MV::Haploid_Other, &mut trio.NUM_HAPLOID_OTHER)
                } else {
                    (MV::Haploid_Denovo, &mut trio.NUM_HAPLOID_DENOVO)
                }
            } else if !Self::isMendelianViolation(mom, dad, kid)? {
                continue;
            } else if denovo {
                (MV::Diploid_Denovo, &mut trio.NUM_DIPLOID_DENOVO)
            } else if mom.isHomVar() && dad.isHomVar() && kid.isHet() {
                (MV::HomVar_HomVar_Het, &mut trio.NUM_HOMVAR_HOMVAR_HET)
            } else if kid.isHom()
                && ((mom.isHomRef() && dad.isHomVar()) || (mom.isHomVar() && dad.isHomRef()))
            {
                (MV::HomRef_HomVar_Hom, &mut trio.NUM_HOMREF_HOMVAR_HOM)
            } else if kid.isHom() && ((mom.isHom() && dad.isHet()) || (mom.isHet() && dad.isHom()))
            {
                (MV::Hom_Het_Hom, &mut trio.NUM_HOM_HET_HOM)
            } else {
                (MV::Other, &mut trio.NUM_OTHER)
            };
            *count = count.wrapping_add(1);

            let mut builder = VariantContextBuilder::fromVariant(&ctx);
            let samples = CollectionUtil::makeSet(sample_names);
            let subset = ctx
                .getGenotypes()
                .subsetToOptionalSamples(samples.iter().copied())
                .map_err(|e| format!("{}: {e}", e.className()))?;
            builder.genotypes(subset);
            builder.attribute(Self::MENDELIAN_VIOLATION_KEY, violation.name());
            for (key, original) in [
                (VCFConstants::ALLELE_COUNT_KEY, Self::ORIGINAL_AC),
                (VCFConstants::ALLELE_FREQUENCY_KEY, Self::ORIGINAL_AF),
                (VCFConstants::ALLELE_NUMBER_KEY, Self::ORIGINAL_AN),
            ] {
                if let Some(attribute) = ctx.getAttribute(key) {
                    builder.attribute(original, attribute.clone());
                }
            }
            self.family_to_violations
                .get_nullable(&trio.FAMILY_ID)
                .push(
                    builder
                        .makeOwned()
                        .map_err(|e| format!("{}: {e}", e.className()))?,
                );
        }
        Ok(())
    }

    fn result(&mut self) -> NativeResult<DetectorResult> {
        Ok(DetectorResult::new(
            self.trios.clone(),
            self.family_to_violations.clone(),
        ))
    }
}

impl MendelianViolationDetector {
    fn isVariant(gts: &[&Genotype]) -> bool {
        gts.iter().any(|gt| gt.isCalled() && !gt.isHomRef())
    }

    fn isMendelianViolation(p1: &Genotype, p2: &Genotype, off: &Genotype) -> NativeResult<bool> {
        let a = off
            .getAllele(0)
            .map_err(|e| format!("{}: {e}", e.className()))?;
        let b = off
            .getAllele(1)
            .map_err(|e| format!("{}: {e}", e.className()))?;
        Ok(
            !((p1.getAlleles().contains(a) && p2.getAlleles().contains(b))
                || (p2.getAlleles().contains(a) && p1.getAlleles().contains(b))),
        )
    }

    fn isInPseudoAutosomalRegion(
        par_intervals: &[Interval],
        chr: &str,
        pos: i32,
    ) -> NativeResult<bool> {
        for par in par_intervals {
            let contig = par.getContig().ok_or("java.lang.NullPointerException: Cannot invoke \"String.equals(Object)\" because the return value of \"htsjdk.samtools.util.Interval.getContig()\" is null")?;
            if contig == chr && pos >= par.getStart() && pos <= par.getEnd() {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

#[derive(Clone, Debug)]
pub struct DetectorResult {
    metrics: Vec<MendelianViolationMetrics>,
    violations: MendelianViolationsByFamily,
}

impl DetectorResult {
    pub fn new(
        metrics: Vec<MendelianViolationMetrics>,
        violations: MendelianViolationsByFamily,
    ) -> Self {
        Self {
            metrics,
            violations,
        }
    }

    pub fn metrics(&mut self) -> &mut [MendelianViolationMetrics] {
        &mut self.metrics
    }

    pub fn violations(&mut self) -> &mut MendelianViolationsByFamily {
        &mut self.violations
    }

    pub fn merge(results: Vec<Self>) -> NativeResult<Self> {
        let (metrics, violations) = results
            .into_iter()
            .map(|child| (child.metrics, child.violations))
            .unzip();
        Ok(Self::new(
            Self::mergeMetrics(metrics)?,
            Self::mergeViolations(violations),
        ))
    }

    fn mergeViolations(results: Vec<MendelianViolationsByFamily>) -> MendelianViolationsByFamily {
        let mut master = MendelianViolationsByFamily::new();
        for child in results {
            master.append(child);
        }
        master
    }

    fn mergeMetrics(
        results: Vec<Vec<MendelianViolationMetrics>>,
    ) -> NativeResult<Vec<MendelianViolationMetrics>> {
        // groupingBy uses computeIfAbsent. Preserve both the Java key
        // spelling and encounter order, including delimiter collisions.
        let mut groups = SampleMap::<Vec<MendelianViolationMetrics>>::new();
        for m in results.into_iter().flatten() {
            let key = format!(
                "{}|{}|{}|{}",
                m.FAMILY_ID.as_deref().unwrap_or("null"),
                m.FATHER.as_deref().unwrap_or("null"),
                m.MOTHER.as_deref().unwrap_or("null"),
                m.OFFSPRING.as_deref().unwrap_or("null")
            );
            groups.compute_if_absent(Some(key), Vec::new).push(m);
        }
        groups
            .into_values()
            .map(|group| {
                let mut merged = MendelianViolationMetrics::default();
                for member in group {
                    merged.merge(&member)?;
                }
                merged.calculateDerivedFields();
                Ok(merged)
            })
            .collect()
    }
}
