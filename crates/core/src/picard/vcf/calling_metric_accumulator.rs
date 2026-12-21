//! Port of `picard/vcf/CallingMetricAccumulator.java` (owner: T27).

#![allow(non_snake_case)]

use super::{
    accumulate_variant_calling_metrics::SampleMap,
    collect_variant_calling_metrics::{
        VariantCallingDetailMetrics as Detail, VariantCallingSummaryMetrics as Summary,
    },
    processor::variant_processor::Accumulator,
};
use crate::picard::{
    cmdline::command_line_program::NativeResult, util::db_snp_bit_set_util::DbSnpBitSets,
};
use ruhtsjdk::htsjdk::{
    samtools::util::{Log, ProgressLogger},
    variant::{
        variantcontext::{Genotype, VariantContext, VariantContextUtils},
        vcf::VCFHeader,
    },
};
use std::sync::{Arc, LazyLock, Mutex, PoisonError};

static PROGRESS: LazyLock<Mutex<ProgressLogger>> = LazyLock::new(|| {
    let log = Log::getInstance("picard.vcf.CallingMetricAccumulator");
    Mutex::new(ProgressLogger::withFrequency(log, 10_000).expect("positive logging frequency"))
});

#[derive(Clone, Debug)]
pub struct CallingResult {
    pub summary: Summary,
    pub details: Vec<Detail>,
}

impl CallingResult {
    pub fn new(summary: Summary, details: Vec<Detail>) -> Self {
        Self { summary, details }
    }

    pub fn merge(results: Vec<Self>) -> NativeResult<Self> {
        let mut summaries = Vec::with_capacity(results.len());
        let mut grouped = SampleMap::<Vec<Detail>>::new();
        for result in results {
            summaries.push(result.summary);
            for detail in result.details {
                let alias = detail.SAMPLE_ALIAS.clone().ok_or(
                    "java.lang.NullPointerException: element cannot be mapped to a null key",
                )?;
                // Collectors.groupingBy inserts new keys via computeIfAbsent.
                grouped
                    .compute_if_absent(Some(alias), Vec::new)
                    .push(detail);
            }
        }
        let mut details = Vec::new();
        for group in grouped.into_values() {
            let mut collapsed = Detail::default();
            collapsed.foldInto(group)?;
            collapsed.calculateDerivedFields();
            details.push(collapsed);
        }
        let mut summary = Summary::default();
        summary.foldInto(summaries)?;
        summary.calculateDerivedFields();
        Ok(Self::new(summary, details))
    }
}

/// GenotypesContext builds a HashMap with the sample count as its initial
/// capacity. Cache the resulting traversal order while the input order stays
/// unchanged. A repeated sample name refers to its last genotype.
#[derive(Default)]
struct SampleOrder {
    names: Vec<Option<String>>,
    offsets: Vec<usize>,
}
impl SampleOrder {
    fn indices(&mut self, genotypes: &[Arc<Genotype>]) -> &[usize] {
        if self.names.len() != genotypes.len()
            || !self
                .names
                .iter()
                .zip(genotypes)
                .all(|(name, gt)| name.as_deref() == gt.getSampleName())
        {
            let mut index = SampleMap::<usize>::with_capacity(genotypes.len());
            self.names.clear();
            for (i, gt) in genotypes.iter().enumerate() {
                let name = gt.getSampleName().map(str::to_owned);
                *index.get_or_insert(name.clone(), || i) = i;
                self.names.push(name);
            }
            self.offsets = index.into_values().collect();
        }
        &self.offsets
    }
}

pub struct CallingMetricAccumulator {
    dbsnp: Arc<DbSnpBitSets>,
    summary_metric: Summary,
    sample_metrics: SampleMap<Detail>,
    sample_order: SampleOrder,
}

fn new_detail(name: &str) -> Detail {
    Detail {
        SAMPLE_ALIAS: Some(name.to_owned()),
        ..Detail::default()
    }
}

impl CallingMetricAccumulator {
    pub fn new(dbsnp: Arc<DbSnpBitSets>) -> Self {
        Self {
            dbsnp,
            summary_metric: Summary::default(),
            sample_metrics: SampleMap::new(),
            sample_order: SampleOrder::default(),
        }
    }

    pub fn setup(&mut self, header: &VCFHeader) -> NativeResult<()> {
        // Preserve even samples that never have a non-reference genotype.
        for name in header.getGenotypeSamples() {
            self.sample_metrics
                .get_or_insert_str(name, || new_detail(name));
        }
        Ok(())
    }

    pub fn getSingletonSample(vc: &VariantContext) -> NativeResult<Option<&str>> {
        let mut sample = None;
        let mut chromosomes = 0;
        for gt in vc
            .getGenotypes()
            .iterator()
            .map_err(|e| format!("{}: {e}", e.className()))?
            .filter(|gt| gt.isHet() || gt.isHomVar())
            .take(2)
        {
            sample = gt.getSampleName();
            chromosomes += if gt.isHet() { 1 } else { 2 };
        }
        Ok(if chromosomes == 1 { sample } else { None })
    }

    fn isVariantExcluded(vc: &VariantContext) -> NativeResult<bool> {
        Ok(!vc.isVariant()
            || vc
                .getGenotypes()
                .iterator()
                .map_err(|e| format!("{}: {e}", e.className()))?
                .all(|gt| gt.isHomRef()))
    }

    fn updateDetailMetric(
        dbsnp: &DbSnpBitSets,
        summary: &mut Summary,
        metric: &mut Detail,
        genotype: &Genotype,
        vc: &VariantContext,
        has_singleton_sample: bool,
    ) -> NativeResult<()> {
        Self::updateSummaryMetric(
            dbsnp,
            &mut metric.summary,
            Some((genotype, summary)),
            vc,
            has_singleton_sample,
        )?;
        // A no-call can still contribute a zero GQ. The return on a
        // no-call belongs to updateSummaryMetric alone.
        if !vc.isFiltered() {
            if genotype.getGQ() == 0 {
                metric.TOTAL_GQ0_VARIANTS = metric.TOTAL_GQ0_VARIANTS.wrapping_add(1);
            }
            if genotype.isHet() {
                metric.numHets = metric.numHets.wrapping_add(1);
            } else if genotype.isHomVar() {
                metric.numHomVar = metric.numHomVar.wrapping_add(1);
            }
        }
        Ok(())
    }

    fn updateSummaryMetric(
        dbsnp: &DbSnpBitSets,
        metric: &mut Summary,
        detail: Option<(&Genotype, &mut Summary)>,
        vc: &VariantContext,
        has_singleton_sample: bool,
    ) -> NativeResult<()> {
        if detail.as_ref().is_some_and(|(gt, _)| gt.isNoCall()) {
            return Ok(());
        }
        if vc.isFiltered() {
            if vc.isSNP() {
                metric.FILTERED_SNPS = metric.FILTERED_SNPS.wrapping_add(1);
            } else if vc.isIndel() {
                metric.FILTERED_INDELS = metric.FILTERED_INDELS.wrapping_add(1);
            }
            return Ok(());
        }
        if has_singleton_sample {
            metric.NUM_SINGLETONS = metric.NUM_SINGLETONS.wrapping_add(1);
        }
        let contig = Some(vc.getContig());
        if vc.isBiallelic() && vc.isSNP() {
            let known = dbsnp.snps.isDbSnpSite(contig, vc.getStart())?;
            let transition = VariantContextUtils::isTransition(vc)
                .map_err(|e| format!("{}: {e}", e.className()))?;
            metric.TOTAL_SNPS = metric.TOTAL_SNPS.wrapping_add(1);
            if known {
                metric.NUM_IN_DB_SNP = metric.NUM_IN_DB_SNP.wrapping_add(1);
            }
            let count = match (known, transition) {
                (true, true) => &mut metric.dbSnpTransitions,
                (true, false) => &mut metric.dbSnpTransversions,
                (false, true) => &mut metric.novelTransitions,
                (false, false) => &mut metric.novelTransversions,
            };
            *count = count.wrapping_add(1);

            if let Some((gt, summary)) = detail
                && gt.isHet()
                && let Some(ad) = gt.getAD()
            {
                let reference = vc.getAlleleIndex(vc.getReference());
                let alternate = reference.wrapping_add(1) % 2;
                let depth = |index: i32| {
                    ad.get(index as usize).copied().map(i64::from).ok_or_else(||format!(
                        "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}",ad.len()
                    ))
                };
                // Preserve the first mutation if the second AD lookup fails.
                let ref_depth = depth(reference)?;
                metric.refAlleleObs = metric.refAlleleObs.wrapping_add(ref_depth);
                let alt_depth = depth(alternate)?;
                metric.altAlleleObs = metric.altAlleleObs.wrapping_add(alt_depth);
                summary.refAlleleObs = summary.refAlleleObs.wrapping_add(ref_depth);
                summary.altAlleleObs = summary.altAlleleObs.wrapping_add(alt_depth);
            }
        } else if vc.isSNP() && vc.getAlternateAlleles().len() > 1 {
            metric.TOTAL_MULTIALLELIC_SNPS += 1.0;
            if dbsnp.snps.isDbSnpSite(contig, vc.getStart())? {
                metric.NUM_IN_DB_SNP_MULTIALLELIC += 1.0;
            }
        } else if vc.isIndel() && !vc.isComplexIndel() {
            let known = dbsnp.indels.isDbSnpSite(contig, vc.getStart())?;
            let insertion = vc.isSimpleInsertion();
            metric.TOTAL_INDELS = metric.TOTAL_INDELS.wrapping_add(1);
            if known {
                metric.NUM_IN_DB_SNP_INDELS = metric.NUM_IN_DB_SNP_INDELS.wrapping_add(1);
            }
            let count = match (known, insertion) {
                (true, true) => &mut metric.dbSnpInsertions,
                (true, false) => &mut metric.dbSnpDeletions,
                (false, true) => &mut metric.novelInsertions,
                (false, false) => &mut metric.novelDeletions,
            };
            *count = count.wrapping_add(1);
        } else if vc.isComplexIndel() {
            metric.TOTAL_COMPLEX_INDELS += 1.0;
            if dbsnp.indels.isDbSnpSite(contig, vc.getStart())? {
                metric.NUM_IN_DB_SNP_COMPLEX_INDELS += 1.0;
            }
        }
        Ok(())
    }
}

impl Accumulator<CallingResult> for CallingMetricAccumulator {
    fn accumulate(&mut self, vc: VariantContext) -> NativeResult<()> {
        PROGRESS
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .recordPosition(Some(vc.getContig()), vc.getStart());
        if Self::isVariantExcluded(&vc)? {
            return Ok(());
        }
        let singleton = Self::getSingletonSample(&vc)?;
        Self::updateSummaryMetric(
            &self.dbsnp,
            &mut self.summary_metric,
            None,
            &vc,
            singleton.is_some(),
        )?;
        let genotypes = vc
            .getGenotypes()
            .iterator()
            .map_err(|e| format!("{}: {e}", e.className()))?
            .as_slice();
        for &i in self.sample_order.indices(genotypes) {
            let gt = &genotypes[i];
            if gt.isHomRef() {
                continue;
            }
            let Some(name) = gt.getSampleName() else {
                self.sample_metrics.get_or_insert(None, Detail::default);
                return Err("java.lang.NullPointerException: Cannot invoke \"String.equals(Object)\" because \"sampleName\" is null".into());
            };
            let metric = self
                .sample_metrics
                .get_or_insert_str(name, || new_detail(name));
            Self::updateDetailMetric(
                &self.dbsnp,
                &mut self.summary_metric,
                metric,
                gt,
                &vc,
                Some(name) == singleton,
            )?;
        }
        Ok(())
    }

    fn result(&mut self) -> NativeResult<CallingResult> {
        let details = self
            .sample_metrics
            .values()
            .cloned()
            .map(|mut metric| {
                metric.calculateDerivedFields();
                metric
            })
            .collect();
        self.summary_metric.calculateDerivedFields();
        Ok(CallingResult::new(self.summary_metric.clone(), details))
    }
}
