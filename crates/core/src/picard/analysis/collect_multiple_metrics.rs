//! Port of picard/analysis/CollectMultipleMetrics.java.
//! Child collectors share the same header, SAM iterator, and reference walker.
#![allow(non_snake_case)]
use super::{
    adapter_utility::DEFAULT_ADAPTER_SEQUENCE,
    artifacts::collect_sequencing_artifact_metrics::{
        ArtifactOptions, CollectSequencingArtifactMetrics,
    },
    chimera_util::{DEFAULT_EXPECTED_ORIENTATIONS, DEFAULT_INSERT_SIZE_LIMIT},
    collect_alignment_summary_metrics::{CollectAlignmentSummaryMetrics, PairOrientation},
    collect_base_distribution_by_cycle::CollectBaseDistributionByCycle,
    collect_gc_bias_metrics::CollectGcBiasMetrics,
    collect_insert_size_metrics::CollectInsertSizeMetrics,
    collect_quality_yield_metrics::CollectQualityYieldMetrics,
    collect_rna_seq_metrics::CollectRnaSeqMetrics,
    directed::rna_seq_metrics_collector::StrandSpecificity,
    mean_quality_by_cycle::MeanQualityByCycle,
    metric_accumulation_level::MetricAccumulationLevel as Level,
    quality_score_distribution::QualityScoreDistribution,
    single_pass_sam_program::{CycleOutput, SinglePassCollector, SinglePassSamProgram},
};
use crate::{
    helpers::hts_records::AlignmentIo,
    picard::{cmdline::command_line_program::NativeResult, util::r_executor::RExecutor},
};
use ruhtsjdk::htsjdk::samtools::{metrics::MetricsFile, util::IntervalList};
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JavaException};
use std::{
    cell::OnceCell,
    collections::{BTreeMap, BTreeSet},
    fmt,
    rc::Rc,
    sync::atomic::Ordering,
};
fn command_error(msg: impl Into<String>) -> JavaException {
    JavaException {
        class: "org.broadinstitute.barclay.argparser.CommandLineException",
        message: Some(msg.into().into()),
    }
}
fn missing(msg: &str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(msg.into()),
    }
}
fn picard_error(msg: String) -> JavaException {
    JavaException {
        class: "picard.PicardException",
        message: Some(msg.into()),
    }
}
fn headers(source: &MetricsFile<i32>) -> MetricsFile<i32> {
    let mut m = MetricsFile::new();
    for h in source.getHeaders() {
        m.addHeader(h.clone());
    }
    m
}
/// Owned fields assigned by a ProgramInterface factory before child argument parsing.
#[derive(Clone, Debug, Default)]
pub struct Parameters {
    pub outbase: String,
    pub outext: String,
    pub input: String,
    pub reference: Option<String>,
    pub metricAccumulationLevel: Vec<Level>,
    pub dbSnp: Option<String>,
    pub intervals: Option<String>,
    pub refflat: Option<String>,
    pub ignoreSequence: Vec<String>,
    pub skipPlotting: bool,
}
pub trait ProgramInterface: fmt::Display {
    fn makeInstanceWithUnpaired(
        &self,
        args: &Parameters,
        _include_unpaired: bool,
    ) -> NativeResult<Instance> {
        self.makeInstance(args)
    }
    fn makeInstance(&self, args: &Parameters) -> NativeResult<Instance>;
    fn needsReferenceSequence(&self) -> bool {
        false
    }
    fn needsRefflatFile(&self) -> bool {
        false
    }
    fn supportsMetricAccumulationLevel(&self) -> bool {
        false
    }
    fn program(&self) -> Option<Program> {
        None
    }
}
/// External implementations can bind the parent's default headers here.
pub trait CustomCollector: SinglePassCollector {
    fn setDefaultHeaders(&mut self, headers: &MetricsFile<i32>);
}
pub enum Instance {
    Builtin(Box<Child>),
    Custom(Box<dyn CustomCollector>),
}
trait Metadata: ProgramInterface {
    fn getSummary(&self) -> &'static str;
    fn getExtensions(&self) -> &'static [&'static str];
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Program {
    CollectAlignmentSummaryMetrics,
    CollectInsertSizeMetrics,
    QualityScoreDistribution,
    MeanQualityByCycle,
    CollectBaseDistributionByCycle,
    CollectGcBiasMetrics,
    RnaSeqMetrics,
    CollectSequencingArtifactMetrics,
    CollectQualityYieldMetrics,
}
impl Program {
    pub const VALUES: [Self; 9] = [
        Self::CollectAlignmentSummaryMetrics,
        Self::CollectInsertSizeMetrics,
        Self::QualityScoreDistribution,
        Self::MeanQualityByCycle,
        Self::CollectBaseDistributionByCycle,
        Self::CollectGcBiasMetrics,
        Self::RnaSeqMetrics,
        Self::CollectSequencingArtifactMetrics,
        Self::CollectQualityYieldMetrics,
    ];
    pub const DEFAULT: [Self; 5] = [
        Self::CollectAlignmentSummaryMetrics,
        Self::CollectBaseDistributionByCycle,
        Self::CollectInsertSizeMetrics,
        Self::MeanQualityByCycle,
        Self::QualityScoreDistribution,
    ];
    pub fn name(self) -> &'static str {
        match self {
            Self::CollectAlignmentSummaryMetrics => "CollectAlignmentSummaryMetrics",
            Self::CollectInsertSizeMetrics => "CollectInsertSizeMetrics",
            Self::QualityScoreDistribution => "QualityScoreDistribution",
            Self::MeanQualityByCycle => "MeanQualityByCycle",
            Self::CollectBaseDistributionByCycle => "CollectBaseDistributionByCycle",
            Self::CollectGcBiasMetrics => "CollectGcBiasMetrics",
            Self::RnaSeqMetrics => "RnaSeqMetrics",
            Self::CollectSequencingArtifactMetrics => "CollectSequencingArtifactMetrics",
            Self::CollectQualityYieldMetrics => "CollectQualityYieldMetrics",
        }
    }
    pub fn valueOf(name: &str) -> NativeResult<Self> {
        Self::VALUES
            .into_iter()
            .find(|p| p.name() == name)
            .ok_or_else(|| {
                command_error(format!("Couldn\x27t find program with value {name}")).into()
            })
    }
    fn metadata(self) -> &'static dyn Metadata {
        match self {
            Self::CollectAlignmentSummaryMetrics => &CollectAlignmentSummaryMetricsProgram,
            Self::CollectInsertSizeMetrics => &CollectInsertSizeMetricsProgram,
            Self::QualityScoreDistribution => &QualityScoreDistributionProgram,
            Self::MeanQualityByCycle => &MeanQualityByCycleProgram,
            Self::CollectBaseDistributionByCycle => &CollectBaseDistributionByCycleProgram,
            Self::CollectGcBiasMetrics => &CollectGcBiasMetricsProgram,
            Self::RnaSeqMetrics => &RnaSeqMetricsProgram,
            Self::CollectSequencingArtifactMetrics => &CollectSequencingArtifactMetricsProgram,
            Self::CollectQualityYieldMetrics => &CollectQualityYieldMetricsProgram,
        }
    }
    pub fn getHelpDoc(self) -> String {
        format!(
            "{}Creates output with \"{}\" appended to OUTPUT.",
            self.getSummary(),
            self.getExtensions().join(", ")
        )
    }
    pub fn getSummary(self) -> &'static str {
        self.metadata().getSummary()
    }
    pub fn getExtensions(self) -> &'static [&'static str] {
        self.metadata().getExtensions()
    }
}
impl fmt::Display for Program {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}
impl ProgramInterface for Program {
    fn program(&self) -> Option<Program> {
        Some(*self)
    }
    fn makeInstance(&self, p: &Parameters) -> NativeResult<Instance> {
        self.metadata().makeInstance(p)
    }
    fn makeInstanceWithUnpaired(&self, p: &Parameters, flag: bool) -> NativeResult<Instance> {
        self.metadata().makeInstanceWithUnpaired(p, flag)
    }
    fn needsReferenceSequence(&self) -> bool {
        self.metadata().needsReferenceSequence()
    }
    fn needsRefflatFile(&self) -> bool {
        self.metadata().needsRefflatFile()
    }
    fn supportsMetricAccumulationLevel(&self) -> bool {
        self.metadata().supportsMetricAccumulationLevel()
    }
}
struct CollectAlignmentSummaryMetricsProgram;
impl fmt::Display for CollectAlignmentSummaryMetricsProgram {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(Program::CollectAlignmentSummaryMetrics.name())
    }
}
impl Metadata for CollectAlignmentSummaryMetricsProgram {
    fn getSummary(&self) -> &'static str {
        "<b>Produces a summary of alignment metrics from a SAM or BAM file.</b>  "
    }
    fn getExtensions(&self) -> &'static [&'static str] {
        &[".alignment_summary_metrics", ".read_length_histogram.pdf"]
    }
}
impl ProgramInterface for CollectAlignmentSummaryMetricsProgram {
    fn supportsMetricAccumulationLevel(&self) -> bool {
        true
    }
    fn makeInstance(&self, p: &Parameters) -> NativeResult<Instance> {
        let mut job = Child::new(Program::CollectAlignmentSummaryMetrics, p);
        job.output = job.metric(0, p);
        if !p.skipPlotting {
            job.put("HISTOGRAM_FILE", job.plot(1, p));
        }
        job.optional("REFERENCE_SEQUENCE", &p.reference);
        job.args.insert(
            "METRIC_ACCUMULATION_LEVEL".into(),
            p.metricAccumulationLevel
                .iter()
                .map(ToString::to_string)
                .collect(),
        );
        Ok(Instance::Builtin(Box::new(job)))
    }
}
struct CollectInsertSizeMetricsProgram;
impl fmt::Display for CollectInsertSizeMetricsProgram {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(Program::CollectInsertSizeMetrics.name())
    }
}
impl Metadata for CollectInsertSizeMetricsProgram {
    fn getSummary(&self) -> &'static str {
        "Collect metrics about the insert size distribution of a paired-end library. "
    }
    fn getExtensions(&self) -> &'static [&'static str] {
        &[".insert_size_metrics", ".insert_size_histogram.pdf"]
    }
}
impl ProgramInterface for CollectInsertSizeMetricsProgram {
    fn supportsMetricAccumulationLevel(&self) -> bool {
        true
    }
    fn makeInstance(&self, p: &Parameters) -> NativeResult<Instance> {
        let mut job = Child::new(Program::CollectInsertSizeMetrics, p);
        job.output = job.metric(0, p);
        if !p.skipPlotting {
            job.put("HISTOGRAM_FILE", job.plot(1, p));
        }
        job.optional("REFERENCE_SEQUENCE", &p.reference);
        job.args.insert(
            "METRIC_ACCUMULATION_LEVEL".into(),
            p.metricAccumulationLevel
                .iter()
                .map(ToString::to_string)
                .collect(),
        );
        Ok(Instance::Builtin(Box::new(job)))
    }
}
struct QualityScoreDistributionProgram;
impl fmt::Display for QualityScoreDistributionProgram {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(Program::QualityScoreDistribution.name())
    }
}
impl Metadata for QualityScoreDistributionProgram {
    fn getSummary(&self) -> &'static str {
        "Chart the distribution of quality scores.  "
    }
    fn getExtensions(&self) -> &'static [&'static str] {
        &[".quality_distribution_metrics", ".quality_distribution.pdf"]
    }
}
impl ProgramInterface for QualityScoreDistributionProgram {
    fn makeInstance(&self, p: &Parameters) -> NativeResult<Instance> {
        let mut job = Child::new(Program::QualityScoreDistribution, p);
        job.output = job.metric(0, p);
        if !p.skipPlotting {
            job.put("CHART_OUTPUT", job.plot(1, p));
        }
        job.optional("REFERENCE_SEQUENCE", &p.reference);
        Ok(Instance::Builtin(Box::new(job)))
    }
}
struct MeanQualityByCycleProgram;
impl fmt::Display for MeanQualityByCycleProgram {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(Program::MeanQualityByCycle.name())
    }
}
impl Metadata for MeanQualityByCycleProgram {
    fn getSummary(&self) -> &'static str {
        "Collect mean quality by cycle."
    }
    fn getExtensions(&self) -> &'static [&'static str] {
        &[".quality_by_cycle_metrics", ".quality_by_cycle.pdf"]
    }
}
impl ProgramInterface for MeanQualityByCycleProgram {
    fn makeInstance(&self, p: &Parameters) -> NativeResult<Instance> {
        let mut job = Child::new(Program::MeanQualityByCycle, p);
        job.output = job.metric(0, p);
        if !p.skipPlotting {
            job.put("CHART_OUTPUT", job.plot(1, p));
        }
        job.optional("REFERENCE_SEQUENCE", &p.reference);
        Ok(Instance::Builtin(Box::new(job)))
    }
}
struct CollectBaseDistributionByCycleProgram;
impl fmt::Display for CollectBaseDistributionByCycleProgram {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(Program::CollectBaseDistributionByCycle.name())
    }
}
impl Metadata for CollectBaseDistributionByCycleProgram {
    fn getSummary(&self) -> &'static str {
        "Chart the nucleotide distribution per cycle in a SAM or BAM file"
    }
    fn getExtensions(&self) -> &'static [&'static str] {
        &[
            ".base_distribution_by_cycle_metrics",
            ".base_distribution_by_cycle.pdf",
        ]
    }
}
impl ProgramInterface for CollectBaseDistributionByCycleProgram {
    fn makeInstance(&self, p: &Parameters) -> NativeResult<Instance> {
        let mut job = Child::new(Program::CollectBaseDistributionByCycle, p);
        job.output = job.metric(0, p);
        if !p.skipPlotting {
            job.put("CHART_OUTPUT", job.plot(1, p));
        }
        job.optional("REFERENCE_SEQUENCE", &p.reference);
        Ok(Instance::Builtin(Box::new(job)))
    }
}
struct CollectGcBiasMetricsProgram;
impl fmt::Display for CollectGcBiasMetricsProgram {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(Program::CollectGcBiasMetrics.name())
    }
}
impl Metadata for CollectGcBiasMetricsProgram {
    fn getSummary(&self) -> &'static str {
        "Collect metrics regarding GC bias. "
    }
    fn getExtensions(&self) -> &'static [&'static str] {
        &[
            ".gc_bias.detail_metrics",
            ".gc_bias.summary_metrics",
            ".gc_bias.pdf",
        ]
    }
}
impl ProgramInterface for CollectGcBiasMetricsProgram {
    fn needsReferenceSequence(&self) -> bool {
        true
    }
    fn supportsMetricAccumulationLevel(&self) -> bool {
        true
    }
    fn makeInstance(&self, p: &Parameters) -> NativeResult<Instance> {
        let mut job = Child::new(Program::CollectGcBiasMetrics, p);
        job.output = job.metric(0, p);
        if !p.skipPlotting {
            job.put("CHART_OUTPUT", job.plot(2, p));
        }
        job.put("SUMMARY_OUTPUT", job.metric(1, p));
        job.put("SCAN_WINDOW_SIZE", "100");
        job.put("MINIMUM_GENOME_FRACTION", "1.0E-5");
        job.put("IS_BISULFITE_SEQUENCED", "false");
        job.put("ASSUME_SORTED", "false");
        job.put("ALSO_IGNORE_DUPLICATES", "false");
        job.optional("REFERENCE_SEQUENCE", &p.reference);
        job.args.insert(
            "METRIC_ACCUMULATION_LEVEL".into(),
            p.metricAccumulationLevel
                .iter()
                .map(ToString::to_string)
                .collect(),
        );
        Ok(Instance::Builtin(Box::new(job)))
    }
}
struct RnaSeqMetricsProgram;
impl fmt::Display for RnaSeqMetricsProgram {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(Program::RnaSeqMetrics.name())
    }
}
impl Metadata for RnaSeqMetricsProgram {
    fn getSummary(&self) -> &'static str {
        "Produces RNA alignment metrics for a SAM or BAM file.  "
    }
    fn getExtensions(&self) -> &'static [&'static str] {
        &[".rna_metrics", ".rna_coverage.pdf"]
    }
}
impl ProgramInterface for RnaSeqMetricsProgram {
    fn needsRefflatFile(&self) -> bool {
        true
    }
    fn supportsMetricAccumulationLevel(&self) -> bool {
        true
    }
    fn makeInstance(&self, p: &Parameters) -> NativeResult<Instance> {
        let mut job = Child::new(Program::RnaSeqMetrics, p);
        job.output = job.metric(0, p);
        if !p.skipPlotting {
            job.put("CHART_OUTPUT", job.plot(1, p));
        }
        job.optional("RIBOSOMAL_INTERVALS", &p.intervals);
        job.optional("REF_FLAT", &p.refflat);
        job.args
            .insert("IGNORE_SEQUENCE".into(), p.ignoreSequence.clone());
        job.put("STRAND_SPECIFICITY", "SECOND_READ_TRANSCRIPTION_STRAND");
        job.args.insert(
            "METRIC_ACCUMULATION_LEVEL".into(),
            p.metricAccumulationLevel
                .iter()
                .map(ToString::to_string)
                .collect(),
        );
        Ok(Instance::Builtin(Box::new(job)))
    }
}
struct CollectSequencingArtifactMetricsProgram;
impl fmt::Display for CollectSequencingArtifactMetricsProgram {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(Program::CollectSequencingArtifactMetrics.name())
    }
}
impl Metadata for CollectSequencingArtifactMetricsProgram {
    fn getSummary(&self) -> &'static str {
        "Collect metrics to quantify single-base sequencing artifacts.  "
    }
    fn getExtensions(&self) -> &'static [&'static str] {
        &[
            ".bait_bias_detail_metrics",
            ".bait_bias_summary_metrics",
            ".pre_adapter_detail_metrics",
            ".pre_adapter_summary_metrics",
            ".error_summary_metrics",
        ]
    }
}
impl ProgramInterface for CollectSequencingArtifactMetricsProgram {
    fn needsReferenceSequence(&self) -> bool {
        true
    }
    fn makeInstance(&self, p: &Parameters) -> NativeResult<Instance> {
        self.makeInstanceWithUnpaired(p, false)
    }
    fn makeInstanceWithUnpaired(
        &self,
        p: &Parameters,
        include_unpaired: bool,
    ) -> NativeResult<Instance> {
        let mut job = Child::new(Program::CollectSequencingArtifactMetrics, p);
        job.output.clone_from(&p.outbase);
        job.put("INCLUDE_UNPAIRED", include_unpaired.to_string());
        job.put("FILE_EXTENSION", p.outext.clone());
        job.optional("DB_SNP", &p.dbSnp);
        job.optional("INTERVALS", &p.intervals);
        job.optional("REFERENCE_SEQUENCE", &p.reference);
        Ok(Instance::Builtin(Box::new(job)))
    }
}
struct CollectQualityYieldMetricsProgram;
impl fmt::Display for CollectQualityYieldMetricsProgram {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(Program::CollectQualityYieldMetrics.name())
    }
}
impl Metadata for CollectQualityYieldMetricsProgram {
    fn getSummary(&self) -> &'static str {
        "Collect metrics about reads that pass quality thresholds and Illumina-specific filters.  "
    }
    fn getExtensions(&self) -> &'static [&'static str] {
        &[".quality_yield_metrics"]
    }
}
impl ProgramInterface for CollectQualityYieldMetricsProgram {
    fn makeInstance(&self, p: &Parameters) -> NativeResult<Instance> {
        let mut job = Child::new(Program::CollectQualityYieldMetrics, p);
        job.output = job.metric(0, p);
        Ok(Instance::Builtin(Box::new(job)))
    }
}
impl Program {
    fn option(self, key: &str) -> Option<(String, bool, bool)> {
        let k = key.to_ascii_uppercase();
        let (name, multi, flag) = match k.as_str() {
            "ARGUMENTS_FILE" => ("ARGUMENTS_FILE", true, false),
            "ASSUME_SORTED" | "AS" => ("ASSUME_SORTED", false, true),
            "COMPRESSION_LEVEL" => ("COMPRESSION_LEVEL", false, false),
            "CREATE_INDEX" => ("CREATE_INDEX", false, true),
            "CREATE_MD5_FILE" => ("CREATE_MD5_FILE", false, true),
            "H" if key == "H"
                && matches!(
                    self,
                    Self::CollectAlignmentSummaryMetrics | Self::CollectInsertSizeMetrics
                ) =>
            {
                ("HISTOGRAM_FILE", false, false)
            }
            "HELP" | "H" => ("HELP", false, true),
            "INPUT" | "I" => ("INPUT", false, false),
            "MAX_RECORDS_IN_RAM" => ("MAX_RECORDS_IN_RAM", false, false),
            "OUTPUT" | "O" => ("OUTPUT", false, false),
            "QUIET" => ("QUIET", false, true),
            "REFERENCE_SEQUENCE" | "R" => ("REFERENCE_SEQUENCE", false, false),
            "SHOWHIDDEN" => ("SHOWHIDDEN", false, true),
            "STOP_AFTER" => ("STOP_AFTER", false, false),
            "TMP_DIR" => ("TMP_DIR", true, false),
            "USE_JDK_DEFLATER" => ("USE_JDK_DEFLATER", false, true),
            "USE_JDK_INFLATER" => ("USE_JDK_INFLATER", false, true),
            "VALIDATION_STRINGENCY" => ("VALIDATION_STRINGENCY", false, false),
            "VERBOSITY" => ("VERBOSITY", false, false),
            "VERSION" => ("VERSION", false, true),
            _ => match self {
                Self::CollectAlignmentSummaryMetrics => match k.as_str() {
                    "ADAPTER_SEQUENCE" => ("ADAPTER_SEQUENCE", true, false),
                    "COLLECT_ALIGNMENT_INFORMATION" => {
                        ("COLLECT_ALIGNMENT_INFORMATION", false, true)
                    }
                    "EXPECTED_PAIR_ORIENTATIONS" => ("EXPECTED_PAIR_ORIENTATIONS", true, false),
                    "HISTOGRAM_FILE" | "H" => ("HISTOGRAM_FILE", false, false),
                    "IS_BISULFITE_SEQUENCED" | "BS" => ("IS_BISULFITE_SEQUENCED", false, true),
                    "MAX_INSERT_SIZE" => ("MAX_INSERT_SIZE", false, false),
                    "METRIC_ACCUMULATION_LEVEL" | "LEVEL" => {
                        ("METRIC_ACCUMULATION_LEVEL", true, false)
                    }
                    _ => return None,
                },
                Self::CollectInsertSizeMetrics => match k.as_str() {
                    "DEVIATIONS" => ("DEVIATIONS", false, false),
                    "HISTOGRAM_FILE" | "H" => ("HISTOGRAM_FILE", false, false),
                    "HISTOGRAM_WIDTH" | "W" => ("HISTOGRAM_WIDTH", false, false),
                    "INCLUDE_DUPLICATES" => ("INCLUDE_DUPLICATES", false, true),
                    "METRIC_ACCUMULATION_LEVEL" | "LEVEL" => {
                        ("METRIC_ACCUMULATION_LEVEL", true, false)
                    }
                    "MINIMUM_PCT" | "M" => ("MINIMUM_PCT", false, false),
                    "MIN_HISTOGRAM_WIDTH" | "MW" => ("MIN_HISTOGRAM_WIDTH", false, false),
                    _ => return None,
                },
                Self::QualityScoreDistribution => match k.as_str() {
                    "ALIGNED_READS_ONLY" => ("ALIGNED_READS_ONLY", false, true),
                    "CHART_OUTPUT" | "CHART" => ("CHART_OUTPUT", false, false),
                    "INCLUDE_NO_CALLS" => ("INCLUDE_NO_CALLS", false, true),
                    "PF_READS_ONLY" | "PF" => ("PF_READS_ONLY", false, true),
                    _ => return None,
                },
                Self::MeanQualityByCycle | Self::CollectBaseDistributionByCycle => match k.as_str()
                {
                    "ALIGNED_READS_ONLY" => ("ALIGNED_READS_ONLY", false, true),
                    "CHART_OUTPUT" | "CHART" => ("CHART_OUTPUT", false, false),
                    "PF_READS_ONLY" => ("PF_READS_ONLY", false, true),
                    _ => return None,
                },
                Self::CollectGcBiasMetrics => match k.as_str() {
                    "ALSO_IGNORE_DUPLICATES" => ("ALSO_IGNORE_DUPLICATES", false, true),
                    "CHART_OUTPUT" | "CHART" => ("CHART_OUTPUT", false, false),
                    "IS_BISULFITE_SEQUENCED" | "BS" => ("IS_BISULFITE_SEQUENCED", false, true),
                    "METRIC_ACCUMULATION_LEVEL" | "LEVEL" => {
                        ("METRIC_ACCUMULATION_LEVEL", true, false)
                    }
                    "MINIMUM_GENOME_FRACTION" | "MGF" => ("MINIMUM_GENOME_FRACTION", false, false),
                    "SCAN_WINDOW_SIZE" | "WINDOW_SIZE" => ("SCAN_WINDOW_SIZE", false, false),
                    "SUMMARY_OUTPUT" | "S" => ("SUMMARY_OUTPUT", false, false),
                    _ => return None,
                },
                Self::RnaSeqMetrics => match k.as_str() {
                    "CHART_OUTPUT" | "CHART" => ("CHART_OUTPUT", false, false),
                    "END_BIAS_BASES" => ("END_BIAS_BASES", false, false),
                    "IGNORE_SEQUENCE" => ("IGNORE_SEQUENCE", true, false),
                    "METRIC_ACCUMULATION_LEVEL" | "LEVEL" => {
                        ("METRIC_ACCUMULATION_LEVEL", true, false)
                    }
                    "MINIMUM_LENGTH" => ("MINIMUM_LENGTH", false, false),
                    "REF_FLAT" => ("REF_FLAT", false, false),
                    "RIBOSOMAL_INTERVALS" => ("RIBOSOMAL_INTERVALS", false, false),
                    "RRNA_FRAGMENT_PERCENTAGE" => ("RRNA_FRAGMENT_PERCENTAGE", false, false),
                    "STRAND_SPECIFICITY" | "STRAND" => ("STRAND_SPECIFICITY", false, false),
                    _ => return None,
                },
                Self::CollectSequencingArtifactMetrics => match k.as_str() {
                    "CONTEXTS_TO_PRINT" => ("CONTEXTS_TO_PRINT", true, false),
                    "CONTEXT_SIZE" => ("CONTEXT_SIZE", false, false),
                    "DB_SNP" => ("DB_SNP", false, false),
                    "FILE_EXTENSION" | "EXT" => ("FILE_EXTENSION", false, false),
                    "INCLUDE_DUPLICATES" | "DUPES" => ("INCLUDE_DUPLICATES", false, true),
                    "INCLUDE_NON_PF_READS" | "NON_PF" => ("INCLUDE_NON_PF_READS", false, true),
                    "INCLUDE_UNPAIRED" | "UNPAIRED" => ("INCLUDE_UNPAIRED", false, true),
                    "INTERVALS" => ("INTERVALS", false, false),
                    "MAXIMUM_INSERT_SIZE" | "MAX_INS" => ("MAXIMUM_INSERT_SIZE", false, false),
                    "MINIMUM_INSERT_SIZE" | "MIN_INS" => ("MINIMUM_INSERT_SIZE", false, false),
                    "MINIMUM_MAPPING_QUALITY" | "MQ" => ("MINIMUM_MAPPING_QUALITY", false, false),
                    "MINIMUM_QUALITY_SCORE" | "Q" => ("MINIMUM_QUALITY_SCORE", false, false),
                    "TANDEM_READS" | "TANDEM" => ("TANDEM_READS", false, true),
                    "USE_OQ" => ("USE_OQ", false, true),
                    _ => return None,
                },
                Self::CollectQualityYieldMetrics => match k.as_str() {
                    "FLOW_MODE" => ("FLOW_MODE", false, true),
                    "INCLUDE_SECONDARY_ALIGNMENTS" => ("INCLUDE_SECONDARY_ALIGNMENTS", false, true),
                    "INCLUDE_SUPPLEMENTAL_ALIGNMENTS" => {
                        ("INCLUDE_SUPPLEMENTAL_ALIGNMENTS", false, true)
                    }
                    "USE_ORIGINAL_QUALITIES" | "OQ" => ("USE_ORIGINAL_QUALITIES", false, true),
                    _ => return None,
                },
            },
        };
        Some((name.to_owned(), multi, flag))
    }
}
/// Values assigned to one child. Option parsing may override the initialized fields.
pub struct Child {
    pub kind: Program,
    pub input: String,
    pub output: String,
    pub args: BTreeMap<String, Vec<String>>,
    interval_list: OnceCell<IntervalList>,
}
impl Child {
    fn new(kind: Program, p: &Parameters) -> Self {
        let mut job = Self {
            kind,
            input: p.input.clone(),
            output: String::new(),
            args: BTreeMap::new(),
            interval_list: OnceCell::new(),
        };
        if kind == Program::CollectAlignmentSummaryMetrics {
            let adapters = DEFAULT_ADAPTER_SEQUENCE.read().unwrap();
            job.args.insert(
                "ADAPTER_SEQUENCE".into(),
                adapters
                    .as_deref()
                    .unwrap_or_default()
                    .iter()
                    .flatten()
                    .map(|s| s.to_string_lossy())
                    .collect(),
            );
            let orientations = DEFAULT_EXPECTED_ORIENTATIONS.read().unwrap();
            job.args.insert(
                "EXPECTED_PAIR_ORIENTATIONS".into(),
                orientations
                    .iter()
                    .flatten()
                    .map(|x| x.name().to_owned())
                    .collect(),
            );
        }
        job
    }
    fn metric(&self, i: usize, p: &Parameters) -> String {
        format!("{}{}{}", p.outbase, self.kind.getExtensions()[i], p.outext)
    }
    fn plot(&self, i: usize, p: &Parameters) -> String {
        format!("{}{}", p.outbase, self.kind.getExtensions()[i])
    }
    fn put(&mut self, k: &str, v: impl Into<String>) {
        self.args.insert(k.into(), vec![v.into()]);
    }
    fn optional(&mut self, k: &str, v: &Option<String>) {
        if let Some(v) = v {
            self.put(k, v);
        }
    }
    pub fn get(&self, k: &str) -> Option<&str> {
        self.all(k).last().map(String::as_str)
    }
    pub fn all(&self, k: &str) -> &[String] {
        self.args.get(k).map_or(&[], Vec::as_slice)
    }
    fn flag(&self, k: &str, default: bool) -> bool {
        self.get(k)
            .map(|x| x.eq_ignore_ascii_case("true"))
            .unwrap_or(default)
    }
    fn int(&self, k: &str, default: i32) -> NativeResult<i32> {
        Ok(self.get(k).map(str::parse).transpose()?.unwrap_or(default))
    }
    fn number(&self, k: &str, default: f64) -> NativeResult<f64> {
        Ok(self.get(k).map(str::parse).transpose()?.unwrap_or(default))
    }
    fn levels(&self) -> NativeResult<Vec<Level>> {
        Ok(self
            .all("METRIC_ACCUMULATION_LEVEL")
            .iter()
            .map(|v| Level::valueOf(v))
            .collect::<Result<_, _>>()?)
    }
    fn parse(&mut self, argv: &[String], use_legacy_parser: &mut bool) -> NativeResult<()> {
        use crate::picard::cmdline::command_line_program::CMM_CHILD_PARSER;
        use std::sync::atomic::AtomicBool;
        // Direct CMM calls retain the Java parser choice across objects. A
        // launch with an explicit session shares only that session's CMM state.
        static DEFAULT_LEGACY: AtomicBool = AtomicBool::new(false);
        let requested = *use_legacy_parser
            || (argv.iter().all(|s| !s.starts_with('-')) && argv.iter().any(|s| s.contains('=')));
        let legacy = CMM_CHILD_PARSER.with_borrow(|context| {
            if let Some(mode) = context {
                let selected = requested || mode.get();
                mode.set(selected);
                selected
            } else {
                DEFAULT_LEGACY.fetch_or(requested, Ordering::SeqCst) || requested
            }
        });
        *use_legacy_parser = legacy;
        let mut seen = BTreeSet::new();
        let selected = self.kind;
        let failed = || {
            command_error(format!(
                "Failed to parse arguments [{}] for {}",
                argv.join(","),
                selected
            ))
        };
        let mut i = 0;
        while i < argv.len() {
            let arg = &argv[i];
            i += 1;
            let token = if legacy {
                arg.as_str()
            } else {
                arg.trim_start_matches('-')
            };
            let (key, val) = token
                .split_once('=')
                .map_or((token, None), |(k, v)| (k, Some(v)));
            let key = if legacy && key.eq_ignore_ascii_case("H") {
                "H"
            } else {
                key
            };
            let Some((k, collection, boolean)) = self.kind.option(key) else {
                if legacy {
                    return Err(failed().into());
                }
                return Err(command_error(format!("{key} is not a recognized option")).into());
            };
            let value = if let Some(raw) = val {
                if legacy && raw.is_empty() && i < argv.len() {
                    i += 1;
                    &argv[i - 1]
                } else {
                    raw
                }
            } else if !legacy && boolean && argv.get(i).is_none_or(|a| a.starts_with('-')) {
                "true"
            } else if !legacy && i < argv.len() {
                i += 1;
                &argv[i - 1]
            } else {
                return Err(failed().into());
            };
            let bad = |message: String| {
                if legacy {
                    failed()
                } else {
                    JavaException {
                        class: "org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue",
                        message: Some(message.into()),
                    }
                }
            };
            if !seen.insert(k.clone()) && !collection {
                if legacy {
                    eprintln!("ERROR: Option '{k}' cannot be specified more than once.");
                }
                return Err(bad(format!(
                    "Illegal argument value: Argument '{k}' cannot be specified more than once."
                ))
                .into());
            }
            let mut parsed = None;
            if k == "METRIC_ACCUMULATION_LEVEL"
                || matches!(
                    selected,
                    Program::RnaSeqMetrics | Program::CollectInsertSizeMetrics
                )
            {
                use rupicard_jdk::java::lang::{double, integer};
                if selected == Program::CollectInsertSizeMetrics
                    && k == "INCLUDE_DUPLICATES"
                    && !legacy
                    && val.is_none()
                    && !value.eq_ignore_ascii_case("true")
                    && !value.eq_ignore_ascii_case("false")
                {
                    return Err(bad(format!("Illegal argument value: Positional arguments were provided ',{value}}}' but no positional argument is defined for this tool.")).into());
                }
                let kind = match k.as_str() {
                    "INCLUDE_DUPLICATES"
                        if selected == Program::CollectInsertSizeMetrics && value == "null" =>
                    {
                        Some(("boolean", "Boolean"))
                    }
                    "MINIMUM_LENGTH" | "END_BIAS_BASES" => Some(("int", "Integer")),
                    "RRNA_FRAGMENT_PERCENTAGE" | "DEVIATIONS" => Some(("double", "Double")),
                    "MINIMUM_PCT" => Some(("float", "Float")),
                    "HISTOGRAM_WIDTH" | "MIN_HISTOGRAM_WIDTH" if value != "null" => {
                        Some(("int", "Integer"))
                    }
                    _ => None,
                };
                if let Some((primitive, boxed)) = kind {
                    if value == "null" {
                        if legacy {
                            let owner = if selected == Program::RnaSeqMetrics {
                                "CollectRnaSeqMetrics"
                            } else {
                                "CollectInsertSizeMetrics"
                            };
                            return Err(JavaException {
                                class: "java.lang.IllegalArgumentException",
                                message: Some(format!("Can not set {primitive} field picard.analysis.{owner}.{k} to null value").into()),
                            }.into());
                        }
                        let name = if k == "MINIMUM_PCT" {
                            "M/MINIMUM_PCT"
                        } else {
                            &k
                        };
                        return Err(bad(format!("Illegal argument value: Argument '{name}' is not a nullable argument type.")).into());
                    }
                    let text = JStr::from(value);
                    let normalized = match primitive {
                        "int" => integer::parseInt(&text).map(|v| v.to_string()),
                        "float" => double::parseFloat(&text).map(|v| v.to_string()),
                        _ => double::parseDouble(&text).map(|v| v.to_string()),
                    };
                    parsed=Some(normalized.map_err(|_|bad(format!("Argument {k} has a bad value: {value}. Failure constructing '{boxed}' from the string '{value}'.")))?);
                } else if value != "null" {
                    let invalid = match k.as_str() {
                        "STRAND_SPECIFICITY" if StrandSpecificity::valueOf(value).is_err() => {
                            Some((
                                "StrandSpecificity",
                                "NONE, FIRST_READ_TRANSCRIPTION_STRAND, SECOND_READ_TRANSCRIPTION_STRAND",
                            ))
                        }
                        "METRIC_ACCUMULATION_LEVEL" if Level::valueOf(value).is_err() => Some((
                            "MetricAccumulationLevel",
                            "ALL_READS, SAMPLE, LIBRARY, READ_GROUP",
                        )),
                        _ => None,
                    };
                    if let Some((kind, values)) = invalid {
                        if legacy {
                            eprintln!("ERROR: '{value}' is not a valid value for {kind}.");
                        }
                        return Err(bad(format!("Argument {k} has a bad value: {value}. '{value}' is not a valid value for {kind}. Allowed values are Possible values: {{{values}}} ")).into());
                    }
                }
            }
            if value == "null" {
                self.args.remove(&k);
                continue;
            }
            let value = parsed.as_deref().unwrap_or(value);
            match k.as_str() {
                "OUTPUT" => self.output = value.into(),
                "INPUT" => self.input = value.into(),
                _ if collection => {
                    let list = self.args.entry(k).or_default();
                    if !list.iter().any(|a| a == value) {
                        list.push(value.into());
                    }
                }
                _ => self.put(&k, value),
            }
        }
        if seen.contains("IGNORE_SEQUENCE") {
            let names = CollectRnaSeqMetrics::orderedIgnoredSequences(self.all("IGNORE_SEQUENCE"))?;
            self.args.insert("IGNORE_SEQUENCE".to_owned(), names);
        }
        Ok(())
    }
    pub fn collector<'a>(
        &'a self,
        h: &MetricsFile<i32>,
    ) -> NativeResult<Box<dyn SinglePassCollector + 'a>> {
        let output = self.output.as_str();
        let input = self.input.as_str();
        let chart = self.get("CHART_OUTPUT");
        let cycle = || CycleOutput {
            input,
            output,
            chart,
            aligned_only: self.flag("ALIGNED_READS_ONLY", false),
            pf_only: self.flag("PF_READS_ONLY", false),
            headers: headers(h),
        };
        let histogram = self.get("HISTOGRAM_FILE");
        Ok(match self.kind {
            Program::CollectAlignmentSummaryMetrics => Box::new(CollectAlignmentSummaryMetrics {
                INPUT: input,
                OUTPUT: output,
                HISTOGRAM_FILE: histogram,
                MAX_INSERT_SIZE: self.int(
                    "MAX_INSERT_SIZE",
                    DEFAULT_INSERT_SIZE_LIMIT.load(Ordering::Relaxed),
                )?,
                EXPECTED_PAIR_ORIENTATIONS: self
                    .all("EXPECTED_PAIR_ORIENTATIONS")
                    .iter()
                    .map(|v| PairOrientation::valueOf(v))
                    .collect::<Result<_, _>>()?,
                ADAPTER_SEQUENCE: self.all("ADAPTER_SEQUENCE"),
                METRIC_ACCUMULATION_LEVEL: self.levels()?,
                IS_BISULFITE_SEQUENCED: self.flag("IS_BISULFITE_SEQUENCED", false),
                COLLECT_ALIGNMENT_INFORMATION: self.flag("COLLECT_ALIGNMENT_INFORMATION", true),
                collector: None,
                reference: None,
                headers: headers(h),
            }),
            Program::CollectInsertSizeMetrics => Box::new(CollectInsertSizeMetrics {
                INPUT: input,
                OUTPUT: output,
                Histogram_FILE: histogram,
                DEVIATIONS: self.number("DEVIATIONS", 10.0)?,
                HISTOGRAM_WIDTH: self.get("HISTOGRAM_WIDTH").map(str::parse).transpose()?,
                MIN_HISTOGRAM_WIDTH: self
                    .get("MIN_HISTOGRAM_WIDTH")
                    .map(str::parse)
                    .transpose()?,
                MINIMUM_PCT: self.get("MINIMUM_PCT").unwrap_or("0.05").parse()?,
                METRIC_ACCUMULATION_LEVEL: self.levels()?,
                INCLUDE_DUPLICATES: self.flag("INCLUDE_DUPLICATES", false),
                multiCollector: None,
                headers: headers(h),
            }),
            Program::QualityScoreDistribution => Box::new(QualityScoreDistribution::new(
                cycle(),
                self.flag("INCLUDE_NO_CALLS", false),
            )),
            Program::MeanQualityByCycle => Box::new(MeanQualityByCycle::new(cycle())),
            Program::CollectBaseDistributionByCycle => {
                Box::new(CollectBaseDistributionByCycle::new(cycle()))
            }
            Program::CollectGcBiasMetrics => Box::new(CollectGcBiasMetrics {
                OUTPUT: output,
                CHART_OUTPUT: chart,
                SUMMARY_OUTPUT: self.get("SUMMARY_OUTPUT").ok_or("Missing SUMMARY_OUTPUT")?,
                REFERENCE_SEQUENCE: self.get("REFERENCE_SEQUENCE"),
                SCAN_WINDOW_SIZE: self.int("SCAN_WINDOW_SIZE", 100)?,
                MINIMUM_GENOME_FRACTION: self.number("MINIMUM_GENOME_FRACTION", 1.0e-5)?,
                METRIC_ACCUMULATION_LEVEL: self.levels()?,
                IS_BISULFITE_SEQUENCED: self.flag("IS_BISULFITE_SEQUENCED", false),
                ALSO_IGNORE_DUPLICATES: self.flag("ALSO_IGNORE_DUPLICATES", false),
                multiCollector: None,
                reference: None,
                details: headers(h),
                summary: headers(h),
            }),
            Program::RnaSeqMetrics => Box::new(CollectRnaSeqMetrics {
                INPUT: input,
                OUTPUT: output,
                REF_FLAT: self.get("REF_FLAT").ok_or("Missing REF_FLAT")?,
                RIBOSOMAL_INTERVALS: self.get("RIBOSOMAL_INTERVALS"),
                STRAND_SPECIFICITY: StrandSpecificity::valueOf(
                    self.get("STRAND_SPECIFICITY")
                        .unwrap_or("SECOND_READ_TRANSCRIPTION_STRAND"),
                )?,
                MINIMUM_LENGTH: self.int("MINIMUM_LENGTH", 500)?,
                CHART_OUTPUT: chart,
                IGNORE_SEQUENCE: self.all("IGNORE_SEQUENCE"),
                RRNA_FRAGMENT_PERCENTAGE: self.number("RRNA_FRAGMENT_PERCENTAGE", 0.8)?,
                METRIC_ACCUMULATION_LEVEL: self.levels()?,
                END_BIAS_BASES: self.int("END_BIAS_BASES", 100)?,
                collector: None,
                plotSubtitle: String::new(),
                file: headers(h),
            }),
            Program::CollectSequencingArtifactMetrics => {
                Box::new(CollectSequencingArtifactMetrics::new(
                    ArtifactOptions {
                        output,
                        intervals: self.get("INTERVALS"),
                        db_snp: self.get("DB_SNP"),
                        min_quality: self.int("MINIMUM_QUALITY_SCORE", 20)?,
                        min_mapping: self.int("MINIMUM_MAPPING_QUALITY", 30)?,
                        min_insert: self.int("MINIMUM_INSERT_SIZE", 60)?,
                        max_insert: self.int("MAXIMUM_INSERT_SIZE", 600)?,
                        unpaired: self.flag("INCLUDE_UNPAIRED", false),
                        duplicates: self.flag("INCLUDE_DUPLICATES", false),
                        include_non_pf: self.flag("INCLUDE_NON_PF_READS", false),
                        tandem: self.flag("TANDEM_READS", false),
                        use_oq: self.flag("USE_OQ", true),
                        size: self.int("CONTEXT_SIZE", 1)?,
                        contexts: self.all("CONTEXTS_TO_PRINT").to_vec(),
                        extension: self.get("FILE_EXTENSION").unwrap_or(""),
                    },
                    headers(h),
                    &self.interval_list,
                ))
            }
            Program::CollectQualityYieldMetrics => Box::new(CollectQualityYieldMetrics {
                output,
                headers: headers(h),
                original: self.flag("USE_ORIGINAL_QUALITIES", true),
                secondary: self.flag("INCLUDE_SECONDARY_ALIGNMENTS", false),
                supplementary: self.flag("INCLUDE_SUPPLEMENTAL_ALIGNMENTS", false),
                flow: self.flag("FLOW_MODE", false),
                collector: None,
            }),
        })
    }
}
pub struct CollectMultipleMetrics {
    pub INPUT: String,
    pub OUTPUT: String,
    pub REFERENCE_SEQUENCE: Option<String>,
    pub ASSUME_SORTED: bool,
    pub STOP_AFTER: i32,
    pub METRIC_ACCUMULATION_LEVEL: Vec<Level>,
    pub FILE_EXTENSION: Option<String>,
    pub PROGRAM: Vec<Program>,
    pub INTERVALS: Option<String>,
    pub DB_SNP: Option<String>,
    pub REF_FLAT: Option<String>,
    pub IGNORE_SEQUENCE: Vec<String>,
    pub INCLUDE_UNPAIRED: bool,
    pub EXTRA_ARGUMENT: Option<Vec<String>>,
    pub DO_NOT_CREATE_PLOTS: bool,
    pub headers: MetricsFile<i32>,
    pub io: AlignmentIo,
    /// Child argument parsers inherit the syntax already selected by the parent.
    pub use_legacy_parser: bool,
    programsToRun: Option<Vec<Rc<dyn ProgramInterface>>>,
}
impl Default for CollectMultipleMetrics {
    fn default() -> Self {
        Self {
            INPUT: String::new(),
            OUTPUT: String::new(),
            REFERENCE_SEQUENCE: None,
            ASSUME_SORTED: true,
            STOP_AFTER: 0,
            METRIC_ACCUMULATION_LEVEL: vec![Level::ALL_READS],
            FILE_EXTENSION: None,
            PROGRAM: Program::DEFAULT.to_vec(),
            INTERVALS: None,
            DB_SNP: None,
            REF_FLAT: None,
            IGNORE_SEQUENCE: Vec::new(),
            INCLUDE_UNPAIRED: false,
            EXTRA_ARGUMENT: None,
            DO_NOT_CREATE_PLOTS: false,
            headers: MetricsFile::new(),
            io: AlignmentIo::default(),
            use_legacy_parser: false,
            programsToRun: None,
        }
    }
}
enum Active<'a> {
    Owned(Box<dyn SinglePassCollector + 'a>),
    Custom(&'a mut dyn SinglePassCollector),
}
impl Active<'_> {
    fn collector(&mut self) -> &mut dyn SinglePassCollector {
        match self {
            Self::Owned(v) => v.as_mut(),
            Self::Custom(v) => *v,
        }
    }
}
impl CollectMultipleMetrics {
    pub fn customCommandLineValidation(&mut self) -> NativeResult<Option<Vec<String>>> {
        let mut errors = vec![];
        if self.PROGRAM.is_empty() {
            errors.push("No programs specified with PROGRAM".to_owned());
        }
        self.programsToRun = Some(Vec::new());
        let list = self
            .PROGRAM
            .iter()
            .copied()
            .map(|p| Rc::new(p) as Rc<dyn ProgramInterface>)
            .collect::<Vec<_>>();
        self.setProgramsToRun(&list)?;
        if !self.DO_NOT_CREATE_PLOTS {
            let r = RExecutor::default();
            if r.runningInGatkLiteDocker().map_err(|e| e.as_exception())? {
                errors.push("Histogram files cannot be written because that requires R, which is not available in the GATK Lite Docker image.".to_owned());
            }
            if let Err(e) = r.executeFromClasspath(
                Some(&JStr::from("picard/analysis/checkRInstallation.R")),
                Some(&[]),
            ) {
                if e.class() != "htsjdk.samtools.SAMException" {
                    return Err(e.as_exception().into());
                }
                errors.push(
                    "R is not installed on this machine. It is required for creating the chart."
                        .to_owned(),
                );
            }
        }
        Ok((!errors.is_empty()).then_some(errors))
    }
    pub fn setProgramsToRun(&mut self, programs: &[Rc<dyn ProgramInterface>]) -> NativeResult<()> {
        let target = self.programsToRun.as_mut().ok_or_else(|| {
            missing(r#"Cannot invoke "java.util.Set.clear()" because "this.programsToRun" is null"#)
        })?;
        target.clear();
        for p in programs {
            if !target
                .iter()
                .any(|q| Rc::ptr_eq(q, p) || p.program().is_some() && p.program() == q.program())
            {
                target.push(p.clone());
            }
        }
        Ok(())
    }
    pub fn doWork(&mut self) -> NativeResult<i32> {
        let mut extra = Self::processAdditionalArguments(self.EXTRA_ARGUMENT.as_deref())?;
        let programs = self.programsToRun.as_ref().ok_or_else(|| {
            missing(
                r#"Cannot invoke "java.util.Set.iterator()" because "this.programsToRun" is null"#,
            )
        })?;
        let mut params = Parameters {
            outbase: self.OUTPUT.clone(),
            outext: self.FILE_EXTENSION.clone().unwrap_or_default(),
            input: self.INPUT.clone(),
            reference: self.REFERENCE_SEQUENCE.clone(),
            metricAccumulationLevel: self.METRIC_ACCUMULATION_LEVEL.clone(),
            dbSnp: self.DB_SNP.clone(),
            intervals: self.INTERVALS.clone(),
            refflat: self.REF_FLAT.clone(),
            ignoreSequence: self.IGNORE_SEQUENCE.clone(),
            skipPlotting: self.DO_NOT_CREATE_PLOTS,
        };
        let mut instances = Vec::with_capacity(programs.len());
        for program in programs {
            if program.needsReferenceSequence() && self.REFERENCE_SEQUENCE.is_none() {
                return Err(picard_error(format!("The {program} program needs a REF Sequence, please set REFERENCE_SEQUENCE in the command line")).into());
            }
            if program.needsRefflatFile() && self.REF_FLAT.is_none() {
                return Err(picard_error(format!("The {program} program needs a gene annotations file, please set REF_FLAT in the command line")).into());
            }
            if self.METRIC_ACCUMULATION_LEVEL != [Level::ALL_READS]
                && !program.supportsMetricAccumulationLevel()
            {
                ruhtsjdk::htsjdk::samtools::util::Log::getInstance("picard.analysis.CollectMultipleMetrics").warn([format!(
                    "The {program} program does not support a metric accumulation level, but METRIC_ACCUMULATION_LEVEL was overridden in the command line. {program} will be run against the entire input."
                )]);
            }
            let mut child = program.makeInstanceWithUnpaired(&params, self.INCLUDE_UNPAIRED)?;
            if let Some(kind) = program.program()
                && let Some(idx) = extra.iter().position(|(k, _)| *k == kind)
            {
                let (_, args) = extra.remove(idx);
                if let Instance::Builtin(job) = &mut child {
                    let parsed = job.parse(&args, &mut self.use_legacy_parser);
                    if job.kind.supportsMetricAccumulationLevel() {
                        // Picard passes the same mutable set to level-aware children.
                        // Even an error may follow an earlier successful LEVEL argument.
                        self.METRIC_ACCUMULATION_LEVEL = job.levels()?;
                        params
                            .metricAccumulationLevel
                            .clone_from(&self.METRIC_ACCUMULATION_LEVEL);
                    }
                    parsed?;
                }
            }
            if let Instance::Custom(job) = &mut child {
                job.setDefaultHeaders(&self.headers);
            }
            instances.push(child);
        }
        if !extra.is_empty() {
            let suffix = extra
                .into_iter()
                .map(|(p, x)| format!("{p}::[{}]", x.join(", ")))
                .collect::<String>();
            return Err(command_error(format!("EXTRA_ARGUMENT values were provided, but corresponding PROGRAM wasn't requested:{suffix}")).into());
        }
        // Earlier collectors must also see levels chosen by later programs.
        for instance in &mut instances {
            if let Instance::Builtin(job) = instance
                && job.kind.supportsMetricAccumulationLevel()
            {
                job.args.insert(
                    "METRIC_ACCUMULATION_LEVEL".into(),
                    params
                        .metricAccumulationLevel
                        .iter()
                        .map(ToString::to_string)
                        .collect(),
                );
            }
        }
        let mut jobs = Vec::with_capacity(instances.len());
        for child in &mut instances {
            jobs.push(match child {
                Instance::Builtin(job) => Active::Owned(job.collector(&self.headers)?),
                Instance::Custom(job) => Active::Custom(job.as_mut()),
            });
        }
        let mut scan = SinglePassSamProgram {
            input: &self.INPUT,
            io: self.io.clone(),
            assume_sorted: self.ASSUME_SORTED,
            stop_after: i64::from(self.STOP_AFTER),
        };
        scan.setReferenceSequence(self.REFERENCE_SEQUENCE.as_deref());
        let mut refs = jobs.iter_mut().map(Active::collector).collect::<Vec<_>>();
        if let Err(error) = scan.makeItSo(&mut refs) {
            if let Some(e) = error.downcast_ref::<ruhtsjdk::htsjdk::samtools::util::IOUtilError>() {
                return Err(JavaException {
                    class: e.className(),
                    message: Some(e.getMessage().into()),
                }
                .into());
            }
            return Err(error);
        }
        Ok(0)
    }
    fn processAdditionalArguments(
        arguments: Option<&[String]>,
    ) -> NativeResult<Vec<(Program, Vec<String>)>> {
        let mut result: Vec<(Program, Vec<String>)> = Vec::new();
        let arguments = arguments.ok_or_else(|| {
            missing(r#"Cannot invoke "java.util.List.iterator()" because "arguments" is null"#)
        })?;
        for text in arguments {
            let invalid = || {
                command_error(format!(
                    "couldn't understand EXTRA_ARGUMENT {text} it doesn't conform to the form '<PROGRAM>::<ARGUMENT_AND_VALUE>'."
                ))
            };
            if text.contains(['\r', '\n', '\u{85}', '\u{2028}', '\u{2029}']) {
                return Err(invalid().into());
            }
            let i = text
                .char_indices()
                .rev()
                .find_map(|(i, _)| (text.len() > i + 2 && text[i..].starts_with("::")).then_some(i))
                .ok_or_else(invalid)?;
            let program = Program::valueOf(&text[..i])?;
            let arg = &text[i + 2..];
            let index = if let Some(k) = result.iter().position(|(k, _)| *k == program) {
                k
            } else {
                result.push((program, Vec::new()));
                result.len() - 1
            };
            let list = &mut result[index].1;
            // Java's optional value consumes one or more literal spaces, never tabs.
            if let Some((i, _)) = arg
                .char_indices()
                .find(|(i, c)| *i > 0 && *c == ' ' && *i + 1 < arg.len())
            {
                list.push(arg[..i].into());
                let suffix = arg[i + 1..].trim_start_matches(' ');
                list.push(if suffix.is_empty() { " " } else { suffix }.into());
            } else {
                list.push(arg.into())
            }
        }
        Ok(result)
    }
}
