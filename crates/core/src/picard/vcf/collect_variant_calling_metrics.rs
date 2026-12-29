//! Port of picard/vcf/CollectVariantCallingMetrics.java (owner T27).
#![allow(non_snake_case)]
use super::{
    calling_metric_accumulator::{CallingMetricAccumulator, CallingResult},
    gvcf_metric_accumulator::GvcfMetricAccumulator,
    processor::variant_processor::{Accumulator, Builder},
    vcf_format_converter::open_variant_reader,
};
use crate::helpers::{exceptions, lifecycle};
use crate::picard::{
    cmdline::command_line_program::{NativeResult, check_files, local_path, warn_if_replaced},
    util::db_snp_bit_set_util::DbSnpBitSetUtil,
};
use ruhtsjdk::htsjdk::{
    samtools::{
        metrics::{MetricBase, MetricField, MetricsFile},
        util::{FormatValue, IOUtil, IntervalList},
    },
    variant::{
        utils::SAMSequenceDictionaryExtractor, variantcontext::VariantContext, vcf::VCFReader,
    },
};
use rupicard_jdk::java::{io::file::absolute, lang::math::round_f64};
use std::{
    ops::{Deref, DerefMut},
    sync::Arc,
};

pub struct CollectVariantCallingMetrics<'a> {
    pub input: &'a str,
    pub output: &'a str,
    pub dbsnp: &'a str,
    pub target_intervals: Option<&'a str>,
    pub sequence_dictionary: Option<&'a str>,
    pub gvcf_input: bool,
    pub thread_count: i32,
    pub headers: MetricsFile<i32>,
}

enum Collector {
    Plain(CallingMetricAccumulator),
    Gvcf(GvcfMetricAccumulator),
}
impl Accumulator<CallingResult> for Collector {
    fn accumulate(&mut self, vc: VariantContext) -> NativeResult<()> {
        match self {
            Self::Plain(a) => a.accumulate(vc),
            Self::Gvcf(a) => a.accumulate(vc),
        }
    }
    fn result(&mut self) -> NativeResult<CallingResult> {
        match self {
            Self::Plain(a) => a.result(),
            Self::Gvcf(a) => a.result(),
        }
    }
}

impl CollectVariantCallingMetrics<'_> {
    pub fn doWork(&mut self) -> NativeResult<i32> {
        let mut inputs = vec![];
        for name in [
            Some(self.input),
            Some(self.dbsnp),
            self.target_intervals,
            self.sequence_dictionary,
        ]
        .into_iter()
        .flatten()
        {
            let path = local_path(name)?;
            IOUtil::assertFileIsReadable(&path)?;
            inputs.push(path);
        }
        let mut reader = open_variant_reader(
            &inputs[0],
            self.target_intervals.is_some() || self.thread_count > 1,
        )?;
        let header = reader.getFileHeader().clone();
        reader.close()?;
        let dict = SAMSequenceDictionaryExtractor::extractDictionary(local_path(
            self.sequence_dictionary.unwrap_or(self.input),
        )?)?;
        let intervals = self
            .target_intervals
            .map(|f| -> NativeResult<_> { Ok(IntervalList::fromPath(local_path(f)?)?.uniqued()?) })
            .transpose()?;
        let log = lifecycle::log("CollectVariantCallingMetrics");
        log.info(["Loading dbSNP file ..."]);
        let db = Arc::new(DbSnpBitSetUtil::createSnpAndIndelBitSetsFromPathWithLog(
            Some(self.dbsnp),
            dict.as_ref(),
            intervals.as_ref(),
            Some(Some(&log)),
        )?);
        log.info(["Starting iteration of variants."]);
        let as_gvcf = self.gvcf_input;
        let mut builder =
            Builder::<Collector, CallingResult>::generatingAccumulatorsBy(move || {
                Ok(if as_gvcf {
                    let mut a = GvcfMetricAccumulator::new(Arc::clone(&db));
                    a.setup(&header)?;
                    Collector::Gvcf(a)
                } else {
                    let mut a = CallingMetricAccumulator::new(Arc::clone(&db));
                    a.setup(&header)?;
                    Collector::Plain(a)
                })
            });
        builder
            .combiningResultsBy(CallingResult::merge)?
            .withInputPaths([self.input])
            .multithreadingBy(self.thread_count)?;
        if let Some(list) = &intervals {
            builder.limitingProcessedRegionsTo(list)?;
        }
        let result = builder.build()?.process()?;
        let names = inputs
            .iter()
            .map(|p| p.to_str().ok_or("Non-UTF8 input"))
            .collect::<Result<Vec<_>, _>>()?;
        let prefix = absolute(self.output.as_ref())?;
        let detail = format!(
            "{prefix}.{}",
            VariantCallingDetailMetrics::getFileExtension()
        );
        let summary = format!(
            "{prefix}.{}",
            VariantCallingSummaryMetrics::getFileExtension()
        );
        // Picard does not check whether it can write the two files.
        check_files(&names, None)?;
        warn_if_replaced(&names, &detail);
        write_metrics(
            &self.headers,
            &detail,
            result
                .details
                .iter()
                .map(VariantCallingDetailMetrics::as_metric),
        )?;
        check_files(&names, None)?;
        warn_if_replaced(&names, &summary);
        write_metrics(&self.headers, &summary, [result.summary.as_metric()])?;
        Ok(0)
    }
    fn invertFromRatio(sum: i64, ratio: f64) -> i64 {
        if ratio.is_nan() {
            0
        } else {
            round_f64(sum as f64 / (ratio + 1.0))
        }
    }
}

pub fn write_metrics(
    headers: &MetricsFile<i32>,
    path: &str,
    rows: impl IntoIterator<Item = MetricBase>,
) -> NativeResult<()> {
    let mut file = MetricsFile::<i32>::new();
    for header in headers.getHeaders() {
        file.addHeader(header.clone());
    }
    for row in rows {
        file.addMetric(row);
    }
    file.writeFile(path)
        .map_err(|e| exceptions::metrics_file(path, e))?;
    Ok(())
}

#[derive(Default, Clone, Debug)]
pub struct VariantCallingSummaryMetrics {
    pub TOTAL_SNPS: i64,
    pub NUM_IN_DB_SNP: i64,
    pub NOVEL_SNPS: i64,
    pub FILTERED_SNPS: i64,
    pub PCT_DBSNP: f32,
    pub DBSNP_TITV: f64,
    pub NOVEL_TITV: f64,
    pub TOTAL_INDELS: i64,
    pub NOVEL_INDELS: i64,
    pub FILTERED_INDELS: i64,
    pub PCT_DBSNP_INDELS: f32,
    pub NUM_IN_DB_SNP_INDELS: i64,
    pub DBSNP_INS_DEL_RATIO: f64,
    pub NOVEL_INS_DEL_RATIO: f64,
    pub TOTAL_MULTIALLELIC_SNPS: f64,
    pub NUM_IN_DB_SNP_MULTIALLELIC: f64,
    pub TOTAL_COMPLEX_INDELS: f64,
    pub NUM_IN_DB_SNP_COMPLEX_INDELS: f64,
    pub SNP_REFERENCE_BIAS: f64,
    pub NUM_SINGLETONS: i64,
    pub refAlleleObs: i64,
    pub altAlleleObs: i64,
    pub novelDeletions: i64,
    pub novelInsertions: i64,
    pub novelTransitions: i64,
    pub novelTransversions: i64,
    pub dbSnpDeletions: i64,
    pub dbSnpInsertions: i64,
    pub dbSnpTransitions: i64,
    pub dbSnpTransversions: i64,
}
impl VariantCallingSummaryMetrics {
    pub fn getFileExtension() -> &'static str {
        "variant_calling_summary_metrics"
    }
    pub fn columns() -> &'static [&'static str] {
        &[
            "TOTAL_SNPS",
            "NUM_IN_DB_SNP",
            "NOVEL_SNPS",
            "FILTERED_SNPS",
            "PCT_DBSNP",
            "DBSNP_TITV",
            "NOVEL_TITV",
            "TOTAL_INDELS",
            "NOVEL_INDELS",
            "FILTERED_INDELS",
            "PCT_DBSNP_INDELS",
            "NUM_IN_DB_SNP_INDELS",
            "DBSNP_INS_DEL_RATIO",
            "NOVEL_INS_DEL_RATIO",
            "TOTAL_MULTIALLELIC_SNPS",
            "NUM_IN_DB_SNP_MULTIALLELIC",
            "TOTAL_COMPLEX_INDELS",
            "NUM_IN_DB_SNP_COMPLEX_INDELS",
            "SNP_REFERENCE_BIAS",
            "NUM_SINGLETONS",
        ]
    }
    fn values(&self) -> Vec<FormatValue> {
        let values = vec![
            self.TOTAL_SNPS.into(),
            self.NUM_IN_DB_SNP.into(),
            self.NOVEL_SNPS.into(),
            self.FILTERED_SNPS.into(),
            self.PCT_DBSNP.into(),
            self.DBSNP_TITV.into(),
            self.NOVEL_TITV.into(),
            self.TOTAL_INDELS.into(),
            self.NOVEL_INDELS.into(),
            self.FILTERED_INDELS.into(),
            self.PCT_DBSNP_INDELS.into(),
            self.NUM_IN_DB_SNP_INDELS.into(),
            self.DBSNP_INS_DEL_RATIO.into(),
            self.NOVEL_INS_DEL_RATIO.into(),
            self.TOTAL_MULTIALLELIC_SNPS.into(),
            self.NUM_IN_DB_SNP_MULTIALLELIC.into(),
            self.TOTAL_COMPLEX_INDELS.into(),
            self.NUM_IN_DB_SNP_COMPLEX_INDELS.into(),
            self.SNP_REFERENCE_BIAS.into(),
            self.NUM_SINGLETONS.into(),
        ];
        values
    }
    pub fn as_metric(&self) -> MetricBase {
        MetricBase::withFields(
            "picard.vcf.CollectVariantCallingMetrics$VariantCallingSummaryMetrics",
            Self::columns()
                .iter()
                .zip(self.values())
                .map(|(k, v)| MetricField::new(*k, v)),
        )
    }
    pub fn merge(&mut self, other: &Self) -> NativeResult<()> {
        self.TOTAL_SNPS = self.TOTAL_SNPS.wrapping_add(other.TOTAL_SNPS);
        self.NUM_IN_DB_SNP = self.NUM_IN_DB_SNP.wrapping_add(other.NUM_IN_DB_SNP);
        self.NOVEL_SNPS = self.NOVEL_SNPS.wrapping_add(other.NOVEL_SNPS);
        self.FILTERED_SNPS = self.FILTERED_SNPS.wrapping_add(other.FILTERED_SNPS);
        self.TOTAL_INDELS = self.TOTAL_INDELS.wrapping_add(other.TOTAL_INDELS);
        self.NOVEL_INDELS = self.NOVEL_INDELS.wrapping_add(other.NOVEL_INDELS);
        self.FILTERED_INDELS = self.FILTERED_INDELS.wrapping_add(other.FILTERED_INDELS);
        self.NUM_IN_DB_SNP_INDELS = self
            .NUM_IN_DB_SNP_INDELS
            .wrapping_add(other.NUM_IN_DB_SNP_INDELS);
        self.TOTAL_MULTIALLELIC_SNPS += other.TOTAL_MULTIALLELIC_SNPS;
        self.NUM_IN_DB_SNP_MULTIALLELIC += other.NUM_IN_DB_SNP_MULTIALLELIC;
        self.TOTAL_COMPLEX_INDELS += other.TOTAL_COMPLEX_INDELS;
        self.NUM_IN_DB_SNP_COMPLEX_INDELS += other.NUM_IN_DB_SNP_COMPLEX_INDELS;
        self.NUM_SINGLETONS = self.NUM_SINGLETONS.wrapping_add(other.NUM_SINGLETONS);
        self.refAlleleObs = self.refAlleleObs.wrapping_add(other.refAlleleObs);
        self.altAlleleObs = self.altAlleleObs.wrapping_add(other.altAlleleObs);
        self.novelDeletions = self.novelDeletions.wrapping_add(other.novelDeletions);
        self.novelInsertions = self.novelInsertions.wrapping_add(other.novelInsertions);
        self.novelTransitions = self.novelTransitions.wrapping_add(other.novelTransitions);
        self.novelTransversions = self
            .novelTransversions
            .wrapping_add(other.novelTransversions);
        self.dbSnpDeletions = self.dbSnpDeletions.wrapping_add(other.dbSnpDeletions);
        self.dbSnpInsertions = self.dbSnpInsertions.wrapping_add(other.dbSnpInsertions);
        self.dbSnpTransitions = self.dbSnpTransitions.wrapping_add(other.dbSnpTransitions);
        self.dbSnpTransversions = self
            .dbSnpTransversions
            .wrapping_add(other.dbSnpTransversions);
        Ok(())
    }
    pub fn foldInto(&mut self, metrics: impl IntoIterator<Item = Self>) -> NativeResult<()> {
        for m in metrics {
            self.merge(&m)?;
        }
        Ok(())
    }

    pub fn calculateDerivedFields(&mut self) {
        self.PCT_DBSNP = self.NUM_IN_DB_SNP as f32 / self.TOTAL_SNPS as f32;
        self.NOVEL_SNPS = self.TOTAL_SNPS.wrapping_sub(self.NUM_IN_DB_SNP);
        self.SNP_REFERENCE_BIAS =
            self.refAlleleObs as f64 / self.refAlleleObs.wrapping_add(self.altAlleleObs) as f64;
        if self.dbSnpTransversions > 0 {
            self.DBSNP_TITV = self.dbSnpTransitions as f64 / self.dbSnpTransversions as f64;
        }
        if self.novelTransversions > 0 {
            self.NOVEL_TITV = self.novelTransitions as f64 / self.novelTransversions as f64;
        }
        self.PCT_DBSNP_INDELS = self.NUM_IN_DB_SNP_INDELS as f32 / self.TOTAL_INDELS as f32;
        self.NOVEL_INDELS = self.TOTAL_INDELS.wrapping_sub(self.NUM_IN_DB_SNP_INDELS);
        if self.dbSnpDeletions > 0 {
            self.DBSNP_INS_DEL_RATIO = self.dbSnpInsertions as f64 / self.dbSnpDeletions as f64;
        }
        if self.novelDeletions > 0 {
            self.NOVEL_INS_DEL_RATIO = self.novelInsertions as f64 / self.novelDeletions as f64;
        }
    }
    pub fn calculateFromDerivedFields(&mut self, total_het_depth: i64) {
        type C = CollectVariantCallingMetrics<'static>;
        self.dbSnpTransversions = C::invertFromRatio(self.NUM_IN_DB_SNP, self.DBSNP_TITV);
        self.dbSnpTransitions = self.NUM_IN_DB_SNP.wrapping_sub(self.dbSnpTransversions);
        self.novelTransversions = C::invertFromRatio(self.NOVEL_SNPS, self.NOVEL_TITV);
        self.novelTransitions = self.NOVEL_SNPS.wrapping_sub(self.novelTransversions);
        self.dbSnpDeletions =
            C::invertFromRatio(self.NUM_IN_DB_SNP_INDELS, self.DBSNP_INS_DEL_RATIO);
        self.dbSnpInsertions = self.NUM_IN_DB_SNP_INDELS.wrapping_sub(self.dbSnpDeletions);
        self.novelDeletions = C::invertFromRatio(self.NOVEL_INDELS, self.NOVEL_INS_DEL_RATIO);
        self.novelInsertions = self.NOVEL_INDELS.wrapping_sub(self.novelDeletions);
        self.refAlleleObs = if self.SNP_REFERENCE_BIAS.is_nan() {
            0
        } else {
            round_f64(total_het_depth as f64 * self.SNP_REFERENCE_BIAS)
        };
        self.altAlleleObs = total_het_depth.wrapping_sub(self.refAlleleObs);
    }
}
#[derive(Default, Clone, Debug)]
pub struct VariantCallingDetailMetrics {
    pub summary: VariantCallingSummaryMetrics,
    pub SAMPLE_ALIAS: Option<String>,
    pub HET_HOMVAR_RATIO: f64,
    pub PCT_GQ0_VARIANTS: f64,
    pub TOTAL_GQ0_VARIANTS: i64,
    pub TOTAL_HET_DEPTH: i64,
    pub numHets: i64,
    pub numHomVar: i64,
}
impl Deref for VariantCallingDetailMetrics {
    type Target = VariantCallingSummaryMetrics;
    fn deref(&self) -> &Self::Target {
        &self.summary
    }
}
impl DerefMut for VariantCallingDetailMetrics {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.summary
    }
}
impl VariantCallingDetailMetrics {
    pub fn getFileExtension() -> &'static str {
        "variant_calling_detail_metrics"
    }
    pub fn columns() -> &'static [&'static str] {
        &[
            "SAMPLE_ALIAS",
            "HET_HOMVAR_RATIO",
            "PCT_GQ0_VARIANTS",
            "TOTAL_GQ0_VARIANTS",
            "TOTAL_HET_DEPTH",
            "TOTAL_SNPS",
            "NUM_IN_DB_SNP",
            "NOVEL_SNPS",
            "FILTERED_SNPS",
            "PCT_DBSNP",
            "DBSNP_TITV",
            "NOVEL_TITV",
            "TOTAL_INDELS",
            "NOVEL_INDELS",
            "FILTERED_INDELS",
            "PCT_DBSNP_INDELS",
            "NUM_IN_DB_SNP_INDELS",
            "DBSNP_INS_DEL_RATIO",
            "NOVEL_INS_DEL_RATIO",
            "TOTAL_MULTIALLELIC_SNPS",
            "NUM_IN_DB_SNP_MULTIALLELIC",
            "TOTAL_COMPLEX_INDELS",
            "NUM_IN_DB_SNP_COMPLEX_INDELS",
            "SNP_REFERENCE_BIAS",
            "NUM_SINGLETONS",
        ]
    }
    fn values(&self) -> Vec<FormatValue> {
        let values = vec![
            self.SAMPLE_ALIAS
                .clone()
                .map_or(FormatValue::Null, FormatValue::String),
            self.HET_HOMVAR_RATIO.into(),
            self.PCT_GQ0_VARIANTS.into(),
            self.TOTAL_GQ0_VARIANTS.into(),
            self.TOTAL_HET_DEPTH.into(),
        ];
        values.into_iter().chain(self.summary.values()).collect()
    }
    pub fn as_metric(&self) -> MetricBase {
        MetricBase::withFields(
            "picard.vcf.CollectVariantCallingMetrics$VariantCallingDetailMetrics",
            Self::columns()
                .iter()
                .zip(self.values())
                .map(|(k, v)| MetricField::new(*k, v)),
        )
    }
    pub fn merge(&mut self, other: &Self) -> NativeResult<()> {
        if let (Some(left), Some(right)) = (&self.SAMPLE_ALIAS, &other.SAMPLE_ALIAS)
            && left != right
        {
            return Err(exceptions::error("java.lang.IllegalStateException", format!("Field SAMPLE_ALIAS is annotated as @MergeByAssertEquals, but found two different values: {left} & {right}")).into());
        }
        if self.SAMPLE_ALIAS.is_none() {
            self.SAMPLE_ALIAS.clone_from(&other.SAMPLE_ALIAS);
        }
        self.summary.merge(&other.summary)?;
        self.TOTAL_GQ0_VARIANTS = self
            .TOTAL_GQ0_VARIANTS
            .wrapping_add(other.TOTAL_GQ0_VARIANTS);
        self.numHets = self.numHets.wrapping_add(other.numHets);
        self.numHomVar = self.numHomVar.wrapping_add(other.numHomVar);
        Ok(())
    }
    pub fn foldInto(&mut self, metrics: impl IntoIterator<Item = Self>) -> NativeResult<()> {
        for m in metrics {
            self.merge(&m)?;
        }
        Ok(())
    }

    pub fn calculateDerivedFields(&mut self) {
        self.summary.calculateDerivedFields();
        self.HET_HOMVAR_RATIO = self.numHets as f64 / self.numHomVar as f64;
        self.PCT_GQ0_VARIANTS =
            self.TOTAL_GQ0_VARIANTS as f64 / self.numHets.wrapping_add(self.numHomVar) as f64;
        self.TOTAL_HET_DEPTH = self.refAlleleObs.wrapping_add(self.altAlleleObs);
    }
    pub fn calculateFromDerivedFields(&mut self) {
        self.numHomVar =
            CollectVariantCallingMetrics::invertFromRatio(self.TOTAL_SNPS, self.HET_HOMVAR_RATIO);
        self.numHets = self.TOTAL_SNPS.wrapping_sub(self.numHomVar);
        self.summary
            .calculateFromDerivedFields(self.TOTAL_HET_DEPTH);
    }
}
