//! Port of `picard/vcf/CallingMetricAccumulator.java` (owner: T27).

#![allow(non_snake_case)]

use super::{
    accumulate_variant_calling_metrics::SampleMap,
    collect_variant_calling_metrics::{
        VariantCallingDetailMetrics as Detail, VariantCallingSummaryMetrics as Summary,
    },
    processor::variant_processor::Accumulator,
};
use crate::helpers::{
    exceptions, lifecycle,
    progress::{SharedProgress, progress_logger},
};
use crate::picard::{
    cmdline::command_line_program::NativeResult, util::db_snp_bit_set_util::DbSnpBitSets,
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{Genotype, VariantContext, VariantContextUtils},
    vcf::VCFHeader,
};
use std::sync::{Arc, LazyLock};

static PROGRESS: LazyLock<SharedProgress> = LazyLock::new(|| {
    SharedProgress::new(progress_logger(
        "CallingMetricAccumulator",
        10_000,
        "Processed",
        "records",
    ))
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
                let alias = detail.SAMPLE_ALIAS.clone().ok_or_else(|| {
                    exceptions::error(
                        "java.lang.NullPointerException",
                        "element cannot be mapped to a null key",
                    )
                })?;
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
pub(crate) struct SampleOrder {
    names: Vec<Option<String>>,
    offsets: Vec<usize>,
}
impl SampleOrder {
    pub(crate) fn indices(&mut self, genotypes: &[Arc<Genotype>]) -> &[usize] {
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

// Equivalence: EQP-VCF-SITE-METRICS
// The summary makes each fallible lookup first, in Picard order. All sample
// updates for this record can use the same answers.
struct Site<'a> {
    vc: &'a VariantContext,
    dbsnp: &'a DbSnpBitSets,
    known: Option<bool>,
    transition: Option<bool>,
}

impl Site<'_> {
    fn known(&mut self) -> NativeResult<bool> {
        if let Some(known) = self.known {
            return Ok(known);
        }
        let sites = if self.vc.isSNP() {
            &self.dbsnp.snps
        } else {
            &self.dbsnp.indels
        };
        let known = sites.isDbSnpSite(Some(self.vc.getContig()), self.vc.getStart())?;
        self.known = Some(known);
        Ok(known)
    }

    fn transition(&mut self) -> NativeResult<bool> {
        if let Some(transition) = self.transition {
            return Ok(transition);
        }
        let transition = VariantContextUtils::isTransition(self.vc)?;
        self.transition = Some(transition);
        Ok(transition)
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
            .iterator()?
            .filter(|gt| gt.isHet() || gt.isHomVar())
            .take(2)
        {
            sample = gt.getSampleName();
            chromosomes += if gt.isHet() { 1 } else { 2 };
        }
        Ok(if chromosomes == 1 { sample } else { None })
    }

    fn isVariantExcluded(vc: &VariantContext) -> NativeResult<bool> {
        Ok(!vc.isVariant() || vc.getGenotypes().iterator()?.all(|gt| gt.isHomRef()))
    }

    fn updateDetailMetric(
        site: &mut Site<'_>,
        summary: &mut Summary,
        metric: &mut Detail,
        genotype: &Genotype,
        has_singleton_sample: bool,
    ) -> NativeResult<()> {
        Self::updateSummaryMetric(
            site,
            &mut metric.summary,
            Some((genotype, summary)),
            has_singleton_sample,
        )?;
        // A no-call can still contribute a zero GQ. The return on a
        // no-call belongs to updateSummaryMetric alone.
        if !site.vc.isFiltered() {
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

    // Equivalence: EQP-VCF-SITE-METRICS
    fn updateSummaryMetric(
        site: &mut Site<'_>,
        metric: &mut Summary,
        detail: Option<(&Genotype, &mut Summary)>,
        has_singleton_sample: bool,
    ) -> NativeResult<()> {
        if detail.as_ref().is_some_and(|(gt, _)| gt.isNoCall()) {
            return Ok(());
        }
        let vc = site.vc;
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
        if vc.isBiallelic() && vc.isSNP() {
            let known = site.known()?;
            let transition = site.transition()?;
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
            {
                let Some(ad) = gt.getAD() else {
                    lifecycle::log("CallingMetricAccumulator").debugLazy(|| {
                        format!(
                            "Skipping aggregation of genotype due to missing allele depth data: {}.",
                            gt.toString()
                        )
                    });
                    return Ok(());
                };
                let reference = vc.getAlleleIndex(vc.getReference());
                let alternate = reference.wrapping_add(1) % 2;
                let depth = |index: i32| {
                    ad.get(index as usize)
                        .copied()
                        .map(i64::from)
                        .ok_or_else(|| {
                            exceptions::error(
                                "java.lang.ArrayIndexOutOfBoundsException",
                                format!("Index {index} out of bounds for length {}", ad.len()),
                            )
                        })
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
            if site.known()? {
                metric.NUM_IN_DB_SNP_MULTIALLELIC += 1.0;
            }
        } else if vc.isIndel() && !vc.isComplexIndel() {
            let known = site.known()?;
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
            if site.known()? {
                metric.NUM_IN_DB_SNP_COMPLEX_INDELS += 1.0;
            }
        }
        Ok(())
    }
}

impl Accumulator<CallingResult> for CallingMetricAccumulator {
    // Equivalence: EQP-VCF-SITE-METRICS
    fn accumulate(&mut self, vc: VariantContext) -> NativeResult<()> {
        PROGRESS.recordPosition(Some(vc.getContig()), vc.getStart());
        if Self::isVariantExcluded(&vc)? {
            return Ok(());
        }
        let singleton = Self::getSingletonSample(&vc)?;
        let mut site = Site {
            vc: &vc,
            dbsnp: &self.dbsnp,
            known: None,
            transition: None,
        };
        Self::updateSummaryMetric(
            &mut site,
            &mut self.summary_metric,
            None,
            singleton.is_some(),
        )?;
        let genotypes = vc.getGenotypes().iterator()?.as_slice();
        for &i in self.sample_order.indices(genotypes) {
            let gt = &genotypes[i];
            if gt.isHomRef() {
                continue;
            }
            let Some(name) = gt.getSampleName() else {
                self.sample_metrics.get_or_insert(None, Detail::default);
                return Err(exceptions::error(
                    "java.lang.NullPointerException",
                    "Cannot invoke \"String.equals(Object)\" because \"sampleName\" is null",
                )
                .into());
            };
            let metric = self
                .sample_metrics
                .get_or_insert_str(name, || new_detail(name));
            Self::updateDetailMetric(
                &mut site,
                &mut self.summary_metric,
                metric,
                gt,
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::picard::util::db_snp_bit_set_util::DbSnpBitSetUtil;
    use ruhtsjdk::htsjdk::variant::vcf::{VCFFileReader, VCFReader};
    use std::fmt::Write;

    const SAMPLES: usize = 5;

    /// SplitMix64
    struct Random(u64);
    impl Random {
        fn below(&mut self, n: usize) -> usize {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            ((z ^ (z >> 31)) % n as u64) as usize
        }
        fn pick<T: Copy>(&mut self, values: &[T]) -> T {
            values[self.below(values.len())]
        }
        fn call(&mut self, quiet: bool, alleles: usize) -> Call {
            let ploidy = self.pick(&[2, 2, 2, 2, 1, 3]);
            let depths = match self.below(40) {
                0 => 1,
                1..8 => 0,
                _ => alleles,
            };
            let missing = self.below(8) == 0;
            let mut allele = || match (quiet, missing, self.below(6)) {
                (true, ..) => Some(0),
                (_, true, _) | (.., 0) => None,
                (.., 1 | 2) => Some(0),
                _ => Some(self.below(alleles)),
            };
            Call {
                alleles: (0..ploidy).map(|_| allele()).collect(),
                depths: (0..depths).map(|_| self.below(90) as i64).collect(),
                quality: self.pick(&[-1, 0, 0, 7, 99]),
            }
        }
        fn row(&mut self) -> Row {
            let alleles = self.pick(&[
                &["A", "G"][..],
                &["C", "T"],
                &["A", "C"],
                &["N", "a"],
                &["A", "*"],
                &["A", "C", "G"],
                &["A", "AT"],
                &["AT", "A"],
                &["AT", "G"],
                &["ATG", "AC"],
                &["A", "AT", "ATT"],
                &["AT", "GC"],
                &["A", "G", "AT"],
                &["A", "<DEL>"],
                &["A"],
            ]);
            // Often only one sample has the variant.
            let quiet = self.below(2) == 0;
            let mut calls: Vec<_> = (0..SAMPLES)
                .map(|_| self.call(quiet, alleles.len()))
                .collect();
            let at = self.below(SAMPLES);
            calls[at] = self.call(false, alleles.len());
            Row {
                contig: self.below(3),
                position: 1 + self.below(12),
                alleles,
                filter: self.pick(&[".", "PASS", ".", "PASS", ".", "q10"]),
                calls,
            }
        }
    }

    struct Call {
        alleles: Vec<Option<usize>>,
        depths: Vec<i64>,
        quality: i32,
    }
    struct Row {
        contig: usize,
        position: usize,
        alleles: &'static [&'static str],
        filter: &'static str,
        calls: Vec<Call>,
    }
    impl Call {
        fn all(&self, test: impl Fn(Option<usize>) -> bool) -> bool {
            self.alleles.iter().all(|&allele| test(allele))
        }
        fn is_alternate_only(&self) -> bool {
            self.alleles[0] > Some(0) && self.all(|allele| allele == self.alleles[0])
        }
        fn is_heterozygous(&self) -> bool {
            self.all(|allele| allele.is_some()) && !self.all(|allele| allele == self.alleles[0])
        }
    }
    impl Row {
        fn text(&self, position: usize) -> String {
            let alternates = match &self.alleles[1..] {
                [] => ".".to_owned(),
                alternates => alternates.join(","),
            };
            let (contig, reference, filter) = (self.contig, self.alleles[0], self.filter);
            let mut text = format!("c{contig}\t{position}\t.\t{reference}\t{alternates}");
            write!(text, "\t.\t{filter}\t.\tGT:AD:GQ").unwrap();
            for call in &self.calls {
                let name = |allele: &Option<usize>| allele.map_or(".".into(), |i| i.to_string());
                let alleles: Vec<_> = call.alleles.iter().map(name).collect();
                let depths: Vec<_> = call.depths.iter().map(ToString::to_string).collect();
                let depths = if depths.is_empty() {
                    ".".into()
                } else {
                    depths.join(",")
                };
                let quality = match call.quality {
                    -1 => ".".to_owned(),
                    quality => quality.to_string(),
                };
                write!(text, "\t{}:{depths}:{quality}", alleles.join("/")).unwrap();
            }
            text + "\n"
        }

        /// The rules of `CallingMetricAccumulator` of Picard, with the lookups of each sample.
        /// The error is that of a sample with too few depths.
        fn count(
            &self,
            known: &[[bool; 2]],
            summary: &mut Summary,
            details: &mut [Detail],
        ) -> Result<(), String> {
            let homozygous = |call: &Call| call.all(|allele| allele == Some(0));
            if self.alleles.len() == 1 || self.calls.iter().all(homozygous) {
                return Ok(());
            }
            let carriers: Vec<_> = (0..SAMPLES)
                .filter(|&i| self.calls[i].is_heterozygous() || self.calls[i].is_alternate_only())
                .collect();
            let singleton = match carriers[..] {
                [one] if self.calls[one].is_heterozygous() => Some(one),
                _ => None,
            };
            self.count_one(known, singleton.is_some(), summary);
            let mut result = Ok(());
            for (i, call) in self.calls.iter().enumerate() {
                if homozygous(call) {
                    continue;
                }
                let detail = &mut details[i];
                if !call.all(|allele| allele.is_none()) {
                    self.count_one(known, singleton == Some(i), detail);
                    let [reference, alternates @ ..] = self.alleles else {
                        unreachable!()
                    };
                    let is_snp =
                        alternates.len() == 1 && reference.len() + alternates[0].len() == 2;
                    if self.filter != "q10" && is_snp && call.is_heterozygous() {
                        match call.depths[..] {
                            [] => {}
                            [_] => {
                                let text = "Index 1 out of bounds for length 1";
                                result = Err(text.to_owned());
                                continue;
                            }
                            [reference, alternate, ..] => {
                                for metric in [&mut *summary, &mut detail.summary] {
                                    metric.refAlleleObs += reference;
                                    metric.altAlleleObs += alternate;
                                }
                            }
                        }
                    }
                }
                if self.filter != "q10" {
                    detail.TOTAL_GQ0_VARIANTS += i64::from(call.quality == 0);
                    detail.numHets += i64::from(call.is_heterozygous());
                    detail.numHomVar += i64::from(call.is_alternate_only());
                }
            }
            result
        }

        /// `updateSummaryMetric` without the depths
        fn count_one(&self, known: &[[bool; 2]], singleton: bool, metric: &mut Summary) {
            let [reference, alternates @ ..] = self.alleles else {
                unreachable!()
            };
            let same = |allele: &&str| allele.len() == reference.len();
            let symbolic = alternates[0].starts_with('<');
            let snp = !symbolic && reference.len() == 1 && alternates.iter().all(same);
            let indel = !symbolic && !alternates.iter().any(same);
            if self.filter == "q10" {
                metric.FILTERED_SNPS += i64::from(snp);
                metric.FILTERED_INDELS += i64::from(indel);
                return;
            }
            metric.NUM_SINGLETONS += i64::from(singleton);
            let site = known.get(self.contig * 16 + self.position);
            let [known_snp, known_indel] = *site.unwrap_or(&[false; 2]);
            let first = alternates[0];
            if snp && alternates.len() == 1 {
                let pair = [reference, first].map(str::to_uppercase);
                let pair = [&*pair[0], &*pair[1]];
                let transition = [["A", "G"], ["G", "A"], ["C", "T"], ["T", "C"]].contains(&pair);
                metric.TOTAL_SNPS += 1;
                metric.NUM_IN_DB_SNP += i64::from(known_snp);
                metric.dbSnpTransitions += i64::from(known_snp && transition);
                metric.dbSnpTransversions += i64::from(known_snp && !transition);
                metric.novelTransitions += i64::from(!known_snp && transition);
                metric.novelTransversions += i64::from(!known_snp && !transition);
            } else if snp {
                metric.TOTAL_MULTIALLELIC_SNPS += 1.0;
                metric.NUM_IN_DB_SNP_MULTIALLELIC += f64::from(known_snp);
            } else if indel {
                let simple = alternates.len() == 1
                    && reference[..1] == first[..1]
                    && (reference.len() == 1 || first.len() == 1);
                let insertion = reference.len() == 1;
                if simple {
                    metric.TOTAL_INDELS += 1;
                    metric.NUM_IN_DB_SNP_INDELS += i64::from(known_indel);
                    metric.dbSnpInsertions += i64::from(known_indel && insertion);
                    metric.dbSnpDeletions += i64::from(known_indel && !insertion);
                    metric.novelInsertions += i64::from(!known_indel && insertion);
                    metric.novelDeletions += i64::from(!known_indel && !insertion);
                } else {
                    metric.TOTAL_COMPLEX_INDELS += 1.0;
                    metric.NUM_IN_DB_SNP_COMPLEX_INDELS += f64::from(known_indel);
                }
            }
        }
    }

    #[test]
    fn each_sample_gets_the_site_of_the_record() {
        let folder = std::env::temp_dir();
        let file = |name| folder.join(format!("sites-{}-{name}.vcf", std::process::id()));
        let [known_file, input] = ["known", "input"].map(file);
        let mut header = "##fileformat=VCFv4.2\n##FILTER=<ID=q10,Description=\"d\">\n".to_owned();
        (0..3).for_each(|i| writeln!(header, "##contig=<ID=c{i},length=15>").unwrap());
        for (key, number, kind) in [
            ("GT", "1", "String"),
            ("AD", "R", "Integer"),
            ("GQ", "1", "Integer"),
        ] {
            let line = format!("##FORMAT=<ID={key},Number={number},Type={kind},Description=\"d\">");
            writeln!(header, "{line}").unwrap();
        }
        let columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
        let mut random = Random(1);
        let (mut failed, mut records, mut changes) = (0, 0, 0);
        let mut total = Summary::default();
        for round in 0..100 {
            // Sites of SNPs and of insertions. The third contig has none.
            let mut known = vec![[false; 2]; 32];
            let mut text = format!("{header}{columns}\n");
            for (at, site) in known
                .iter_mut()
                .enumerate()
                .filter(|(at, _)| (1..13).contains(&(at % 16)))
            {
                for (kind, alternate) in ["G", "AT"].into_iter().enumerate() {
                    if random.below(3) == 0 {
                        site[kind] = true;
                        let (contig, position) = (at / 16, at % 16);
                        writeln!(text, "c{contig}\t{position}\t.\tA\t{alternate}\t.\t.\t.")
                            .unwrap();
                    }
                }
            }
            std::fs::write(&known_file, text).unwrap();
            let mut rows: Vec<_> = (0..20).map(|_| random.row()).collect();
            rows.sort_by_key(|row| (row.contig, row.position));
            let mut text = format!("{header}{columns}\tFORMAT");
            (0..SAMPLES).for_each(|i| write!(text, "\ts{i}").unwrap());
            text.push('\n');
            text.extend(rows.iter().map(|row| row.text(row.position)));
            std::fs::write(&input, text).unwrap();

            let sites = DbSnpBitSetUtil::createSnpAndIndelBitSets(Some(&known_file), None).unwrap();
            let mut reader = VCFFileReader::withRequirement(&input, false).unwrap();
            let mut found = CallingMetricAccumulator::new(Arc::new(sites));
            found.setup(reader.getFileHeader()).unwrap();
            let mut summary = Summary::default();
            let mut details = Vec::from_iter((0..SAMPLES).map(|i| new_detail(&format!("s{i}"))));
            for (i, (row, record)) in rows.iter().zip(reader.iterator().unwrap()).enumerate() {
                let expected = row.count(&known, &mut summary, &mut details);
                let result = found.accumulate(record.unwrap()).map_err(|e| e.to_string());
                let what = format!("round {round}: {}", row.text(row.position));
                records += 1;
                if let Err(expected) = expected {
                    assert!(result.unwrap_err().ends_with(expected.as_str()), "{what}");
                    failed += 1;
                    break;
                }
                assert_eq!(result, Ok(()), "{what}");
                assert_eq!(
                    format!("{:?}", found.summary_metric),
                    format!("{summary:?}"),
                    "{what}"
                );
                let mut samples: Vec<_> = found.sample_metrics.values().collect();
                samples.sort_by(|a, b| a.SAMPLE_ALIAS.cmp(&b.SAMPLE_ALIAS));
                assert_eq!(format!("{samples:?}"), format!("{details:?}"), "{what}");
                let place = |row: &Row| (row.contig, row.position);
                if i > 0 && place(&rows[i - 1]) == place(row) {
                    let site = known.get(row.contig * 16 + row.position);
                    changes += usize::from(site.is_some_and(|site| site[0] != site[1]));
                }
            }
            total.foldInto([summary]).unwrap();
        }
        for file in [known_file, input] {
            std::fs::remove_file(file).unwrap();
        }
        // Every kind of site is there, and records of one place whose answers differ.
        let kinds = [
            total.dbSnpTransitions,
            total.dbSnpTransversions,
            total.dbSnpInsertions,
            total.dbSnpDeletions,
            total.novelInsertions,
            total.novelDeletions,
            total.NUM_IN_DB_SNP_MULTIALLELIC as i64,
            total.NUM_IN_DB_SNP_COMPLEX_INDELS as i64,
            total.NUM_SINGLETONS,
        ];
        assert!(kinds.iter().all(|&n| n > 10), "{total:?}");
        assert!(
            records > 1500 && changes > 50 && failed > 2,
            "{records} {changes} {failed}"
        );
    }

    /// Genotypes that look like those of the reference, with the answer of Picard: how many SNPs
    /// the summary counts, or the error.
    #[test]
    fn a_record_counts_unless_every_sample_has_only_the_reference() {
        let folder = std::env::temp_dir();
        let file = |name| folder.join(format!("homref-{}-{name}.vcf", std::process::id()));
        let [known, input] = ["known", "input"].map(file);
        let header = "##fileformat=VCFv4.2\n##contig=<ID=c,length=15>\n";
        let columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
        std::fs::write(&known, format!("{header}{columns}\n")).unwrap();
        let sites = DbSnpBitSetUtil::createSnpAndIndelBitSets(Some(&known), None).unwrap();
        let sites = Arc::new(sites);
        let check = |genotypes: &str, samples: usize, expected: Result<i64, &str>| {
            let names: String = (0..samples).map(|i| format!("\ts{i}")).collect();
            let row = format!("c\t5\t.\tA\tC\t.\tPASS\t.\t{genotypes}\n");
            std::fs::write(&input, format!("{header}{columns}\tFORMAT{names}\n{row}")).unwrap();
            let mut reader = VCFFileReader::withRequirement(&input, false).unwrap();
            let mut metrics = CallingMetricAccumulator::new(Arc::clone(&sites));
            metrics.setup(reader.getFileHeader()).unwrap();
            let record = reader.iterator().unwrap().next().unwrap().unwrap();
            let found = metrics.accumulate(record).map_err(|e| e.to_string());
            let found = found.map(|()| metrics.summary_metric.TOTAL_SNPS);
            match (&found, expected) {
                (Err(found), Err(text)) => assert!(found.contains(text), "{genotypes:?}: {found}"),
                _ => assert_eq!(found, expected.map_err(str::to_owned), "{genotypes:?}"),
            }
        };
        check("GT\t0/0", 1, Ok(0));
        check("GT\t0|0\t0/0", 2, Ok(0));
        // One name less or more in the header
        check("GT\t0|0\t0/0", 1, Ok(0));
        let missing = "there are 2 genotypes while the header requires that 3 genotypes be present";
        check("GT\t0|0\t0/0", 3, Err(missing));
        for (genotypes, expected) in [
            ("GT", Err("there are 0 genotypes")),
            ("GT\t", Ok(1)),
            ("GT:DP\t0/0:1", Ok(0)),
            ("GT\t0/0\t", Ok(0)),
            ("GT\t./.", Ok(1)),
            ("GT\t0/.", Ok(1)),
            ("GT\t1/0", Ok(1)),
            ("GT\t0|1", Ok(1)),
            ("GT\t0:0", Err("There are too many keys for the sample s0")),
            ("GT\t0/0:", Err("There are too many keys for the sample s0")),
            ("GT\t00/0", Ok(0)),
            ("GT\t0", Ok(0)),
            ("GT\t0|0|0", Ok(0)),
            // Java's parseInt takes the digits of every script.
            ("GT\t0/\u{ff10}", Ok(0)),
            ("DP\t0/0", Err("For input string: \"0/0\"")),
        ] {
            check(genotypes, 1, expected);
        }
        let mut many = "GT".to_owned() + &"\t0/0".repeat(128);
        check(&many, 128, Ok(0));
        many.pop();
        many.push('1');
        check(&many, 128, Ok(1));
        for file in [known, input] {
            std::fs::remove_file(file).unwrap();
        }
    }
}
