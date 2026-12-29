//! Port of picard/analysis/CollectMultipleMetrics.java.
//! Child collectors share the same header, SAM iterator, and reference walker.
#![allow(non_snake_case)]
use super::{
    artifacts::collect_sequencing_artifact_metrics::{
        ArtifactOptions, CollectSequencingArtifactMetrics,
    },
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
    single_pass_sam_program::{CycleOutput, SameThread, SinglePassCollector, SinglePassSamProgram},
};
use crate::helpers::exceptions;
use crate::helpers::exceptions::{illegal_argument, null, picard_error};
use crate::{
    helpers::{
        args_schema::caller_arguments,
        collector_threads::CollectorSource,
        hts_records::AlignmentIo,
        lifecycle::{self, SystemErr, log4j_warning},
    },
    picard::{
        cmdline::{
            command_line_program::NativeResult,
            command_line_syntax_translater::CommandLineSyntaxTranslater,
        },
        util::r_executor::RExecutor,
    },
};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileWriterImpl,
    metrics::{MetricHeader, MetricsFile},
    util::IntervalList,
};
use rupicard_barclay::command_line_parsers::{
    CallerArguments, Collection, CollectionClass, CommandLineArgumentParser, CommandLineParser,
    CommandLineParserOptions, EnumClass, Field, FieldValue, LegacyCommandLineArgumentParser, Value,
};
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JavaException};
use std::{cell::RefCell, fmt, rc::Rc, sync::OnceLock};
fn command_error(msg: impl Into<String>) -> JavaException {
    exceptions::error(
        "org.broadinstitute.barclay.argparser.CommandLineException",
        msg.into(),
    )
}
/// The arguments of `ProgramInterface.makeInstance`. The two sets are objects of the parent.
/// Java passes them on without a copy, so an extra argument of one child changes them for all.
#[derive(Clone)]
pub struct Parameters {
    pub outbase: Option<String>,
    pub outext: String,
    pub input: String,
    pub reference: Option<String>,
    pub metricAccumulationLevel: Rc<RefCell<Collection>>,
    pub dbSnp: Option<String>,
    pub intervals: Option<String>,
    pub refflat: Option<String>,
    pub ignoreSequence: Rc<RefCell<Collection>>,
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
                let cause = illegal_argument(format!(
                    "No enum constant picard.analysis.CollectMultipleMetrics.Program.{name}"
                ));
                let class = "org.broadinstitute.barclay.argparser.CommandLineException";
                let message = format!("Couldn't find program with value {name}");
                exceptions::caused(exceptions::error(class, message), cause).into()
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
        let mut job = Child::new(Program::CollectAlignmentSummaryMetrics, p)?;
        job.set("OUTPUT", job.metric(0, p));
        if !p.skipPlotting {
            job.set("HISTOGRAM_FILE", job.plot(1, p));
        }
        job.setReferenceSequence(p.reference.as_deref());
        job.share("METRIC_ACCUMULATION_LEVEL", &p.metricAccumulationLevel);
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
        let mut job = Child::new(Program::CollectInsertSizeMetrics, p)?;
        job.set("OUTPUT", job.metric(0, p));
        if !p.skipPlotting {
            job.set("Histogram_FILE", job.plot(1, p));
        }
        job.setReferenceSequence(p.reference.as_deref());
        job.share("METRIC_ACCUMULATION_LEVEL", &p.metricAccumulationLevel);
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
        let mut job = Child::new(Program::QualityScoreDistribution, p)?;
        job.set("OUTPUT", job.metric(0, p));
        if !p.skipPlotting {
            job.set("CHART_OUTPUT", job.plot(1, p));
        }
        job.setReferenceSequence(p.reference.as_deref());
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
        let mut job = Child::new(Program::MeanQualityByCycle, p)?;
        job.set("OUTPUT", job.metric(0, p));
        if !p.skipPlotting {
            job.set("CHART_OUTPUT", job.plot(1, p));
        }
        job.setReferenceSequence(p.reference.as_deref());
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
        let mut job = Child::new(Program::CollectBaseDistributionByCycle, p)?;
        job.set("OUTPUT", job.metric(0, p));
        if !p.skipPlotting {
            job.set("CHART_OUTPUT", job.plot(1, p));
        }
        job.setReferenceSequence(p.reference.as_deref());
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
        let mut job = Child::new(Program::CollectGcBiasMetrics, p)?;
        job.set("OUTPUT", job.metric(0, p));
        if !p.skipPlotting {
            job.set("CHART_OUTPUT", job.plot(2, p));
        }
        job.set("SUMMARY_OUTPUT", job.metric(1, p));
        job.set("SCAN_WINDOW_SIZE", Value::Integer(100));
        job.set("MINIMUM_GENOME_FRACTION", Value::Double(1.0e-5));
        job.set("IS_BISULFITE_SEQUENCED", Value::Boolean(false));
        job.set("ASSUME_SORTED", Value::Boolean(false));
        job.set("ALSO_IGNORE_DUPLICATES", Value::Boolean(false));
        job.setReferenceSequence(p.reference.as_deref());
        job.share("METRIC_ACCUMULATION_LEVEL", &p.metricAccumulationLevel);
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
        let mut job = Child::new(Program::RnaSeqMetrics, p)?;
        job.set("OUTPUT", job.metric(0, p));
        if !p.skipPlotting {
            job.set("CHART_OUTPUT", job.plot(1, p));
        }
        job.set("RIBOSOMAL_INTERVALS", file(p.intervals.as_deref()));
        job.set("REF_FLAT", file(p.refflat.as_deref()));
        job.share("IGNORE_SEQUENCE", &p.ignoreSequence);
        job.set_constant("STRAND_SPECIFICITY", "SECOND_READ_TRANSCRIPTION_STRAND");
        job.share("METRIC_ACCUMULATION_LEVEL", &p.metricAccumulationLevel);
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
        let mut job = Child::new(Program::CollectSequencingArtifactMetrics, p)?;
        // `new File(outbase)`. The other programs append an extension to a null.
        let outbase = p.outbase.as_deref();
        let null = || exceptions::without_message("java.lang.NullPointerException");
        job.set("OUTPUT", file(Some(outbase.ok_or_else(null)?)));
        job.set("FILE_EXTENSION", Value::String(p.outext.clone()));
        job.set("DB_SNP", file(p.dbSnp.as_deref()));
        job.set("INTERVALS", file(p.intervals.as_deref()));
        job.set("INCLUDE_UNPAIRED", Value::Boolean(include_unpaired));
        job.setReferenceSequence(p.reference.as_deref());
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
        let mut job = Child::new(Program::CollectQualityYieldMetrics, p)?;
        job.set("OUTPUT", job.metric(0, p));
        Ok(Instance::Builtin(Box::new(job)))
    }
}
/// `new File(path)`, or null.
fn file(path: Option<&str>) -> Option<Value> {
    path.map(|path| Value::File(path.to_owned()))
}
/// A child program: the fields of the Java object which its own parser may change.
/// `caller` starts with the initial values of the class, and `makeInstance` assigns the others.
pub struct Child {
    pub kind: Program,
    caller: CallerArguments,
    /// `REFERENCE_SEQUENCE` of the program. The argument of this name is another field, which
    /// nothing reads after the child's parser has checked it.
    reference: Option<String>,
}
impl Child {
    fn new(kind: Program, p: &Parameters) -> NativeResult<Self> {
        let class = match kind {
            Program::RnaSeqMetrics => "CollectRnaSeqMetrics",
            _ => kind.name(),
        };
        let mut job = Self {
            kind,
            caller: caller_arguments(class)?,
            reference: None,
        };
        // The parent has made its own value the default of every program created later.
        let limit = SAMFileWriterImpl::getDefaultMaxRecordsInRam();
        job.set("MAX_RECORDS_IN_RAM", Value::Integer(limit));
        job.set("INPUT", file(Some(&p.input)));
        Ok(job)
    }
    fn setReferenceSequence(&mut self, reference: Option<&str>) {
        self.reference = reference.map(str::to_owned);
    }
    fn metric(&self, i: usize, p: &Parameters) -> Option<Value> {
        let extension = self.kind.getExtensions()[i];
        let outbase = p.outbase.as_deref().unwrap_or("null");
        file(Some(&format!("{outbase}{extension}{}", p.outext)))
    }
    fn plot(&self, i: usize, p: &Parameters) -> Option<Value> {
        let extension = self.kind.getExtensions()[i];
        let outbase = p.outbase.as_deref().unwrap_or("null");
        file(Some(&format!("{outbase}{extension}")))
    }

    fn field(&self, name: &str) -> &Field {
        let mut fields = self.caller.arguments.iter().map(|(_, field)| field);
        fields
            .find(|field| field.name == name)
            .unwrap_or_else(|| panic!("{} has no field {name}", self.kind))
    }
    fn assign(&mut self, name: &str, value: FieldValue) {
        let mut fields = self.caller.arguments.iter_mut().map(|(_, field)| field);
        fields
            .find(|field| field.name == name)
            .unwrap_or_else(|| panic!("{} has no field {name}", self.kind))
            .value = value;
    }
    fn set(&mut self, name: &str, value: impl Into<Option<Value>>) {
        self.assign(name, FieldValue::Scalar(value.into()));
    }
    fn set_constant(&mut self, name: &str, constant: &str) {
        let value = self.field(name).class.construct(constant);
        self.set(name, value);
    }
    /// Assigns a collection object of the parent. What one child adds, every child gets.
    fn share(&mut self, name: &str, collection: &Rc<RefCell<Collection>>) {
        self.assign(name, FieldValue::Collection(Some(collection.clone())));
    }
    /// `getCommandLineParserForArgs(argv).parseArguments(System.err, argv)`.
    fn parse(&mut self, argv: &[String], use_legacy_parser: &mut bool) -> NativeResult<()> {
        use crate::picard::cmdline::command_line_program::CMM_CHILD_PARSER;
        use std::sync::atomic::{AtomicBool, Ordering};
        // Direct CMM calls retain the Java parser choice across objects. A
        // launch with an explicit session shares only that session's CMM state.
        static DEFAULT_LEGACY: AtomicBool = AtomicBool::new(false);
        let units: Vec<_> = argv.iter().map(|arg| JStr::from(arg.as_str())).collect();
        let requested =
            CommandLineSyntaxTranslater::isLegacyPicardStyle(&units) || *use_legacy_parser;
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
        // The parser works on the collections of this object, and on copies of the other values.
        let caller = self.caller.clone();
        let mut parser: Box<dyn CommandLineParser> = if legacy {
            Box::new(LegacyCommandLineArgumentParser::new(
                caller.without_special_arguments(),
                log4j_warning,
            )?)
        } else {
            Box::new(CommandLineArgumentParser::new(
                caller,
                &[CommandLineParserOptions::APPEND_TO_COLLECTIONS],
                log4j_warning,
            )?)
        };
        let success = parser.parseArguments(&mut SystemErr, argv)?;
        if !success {
            return Err(command_error(format!(
                "Failed to parse arguments [{}] for {}",
                argv.join(","),
                self.kind
            ))
            .into());
        }
        for field in parser.getFields() {
            self.assign(&field.name, field.value.clone());
        }
        Ok(())
    }
    /// The values that the program uses, as the collector reads them. Java's programs read their
    /// fields in `setup` and later, after all children have been parsed. A later child can still
    /// change the shared collections, so this comes after the last parser too.
    pub fn settings(&self, headers: &MetricsFile<i32>) -> Settings {
        let fields = self.caller.arguments.iter();
        Settings {
            kind: self.kind,
            reference: self.reference.clone(),
            headers: headers.getHeaders().to_vec(),
            values: fields
                .map(|(_, field)| (field.name.to_string(), Setting::of(field)))
                .collect(),
            interval_list: OnceLock::new(),
        }
    }
}
/// A value of a child, without the class of an enum constant, which cannot leave its thread.
enum Setting {
    Null,
    Boolean(bool),
    Integer(i32),
    /// Any other number, as `doubleValue()`.
    Number(f64),
    /// A string or a path.
    Text(String),
    /// The name of an enum constant.
    Constant(String),
    /// The names of the elements.
    Names(Vec<String>),
}
impl Setting {
    fn of(field: &Field) -> Self {
        if let Some(elements) = field.elements() {
            return Self::Names(elements.iter().into_iter().map(Value::name).collect());
        }
        match field.get() {
            None => Self::Null,
            Some(Value::Boolean(value)) => Self::Boolean(*value),
            Some(Value::Integer(value)) => Self::Integer(*value),
            Some(value @ (Value::Long(_) | Value::Float(_) | Value::Double(_))) => {
                Self::Number(value.doubleValue())
            }
            Some(Value::String(text) | Value::File(text) | Value::Other { source: text, .. }) => {
                Self::Text(text.clone())
            }
            Some(value @ Value::Enum(..)) => Self::Constant(value.name()),
        }
    }
}
/// A child program after its parser has run. Its collector can be made on any thread.
pub struct Settings {
    kind: Program,
    reference: Option<String>,
    headers: Vec<MetricHeader>,
    values: Vec<(String, Setting)>,
    interval_list: OnceLock<IntervalList>,
}
impl CollectorSource for Settings {
    /// Tenths of a second for three million reads of 100 bases.
    /// Measured. The second number is for each accumulation level after the first one.
    fn cost(&self) -> u32 {
        let (first, further) = match self.kind {
            Program::CollectAlignmentSummaryMetrics => (23, 17),
            Program::RnaSeqMetrics => (20, 17),
            Program::CollectGcBiasMetrics => (12, 4),
            Program::CollectSequencingArtifactMetrics => (11, 0),
            Program::QualityScoreDistribution => (6, 0),
            Program::CollectQualityYieldMetrics | Program::CollectBaseDistributionByCycle => (5, 0),
            Program::MeanQualityByCycle => (4, 0),
            Program::CollectInsertSizeMetrics => (3, 1),
        };
        let levels = if further > 0 {
            self.names("METRIC_ACCUMULATION_LEVEL").iter().count() as u32
        } else {
            1
        };
        first + further * levels.saturating_sub(1)
    }
    /// The program with the values of its fields. A file which it needs may be null.
    fn collector(&self) -> NativeResult<Box<dyn SinglePassCollector + '_>> {
        let input = self.text("INPUT");
        let output = self.text("OUTPUT");
        let cycle = || CycleOutput {
            input,
            output,
            chart: self.text("CHART_OUTPUT"),
            aligned_only: self.flag("ALIGNED_READS_ONLY"),
            pf_only: self.flag("PF_READS_ONLY"),
            headers: self.headers(),
        };
        Ok(match self.kind {
            Program::CollectAlignmentSummaryMetrics => Box::new(CollectAlignmentSummaryMetrics {
                INPUT: input,
                REFERENCE_SEQUENCE: self.reference.as_deref(),
                OUTPUT: output,
                HISTOGRAM_FILE: self.text("HISTOGRAM_FILE"),
                MAX_INSERT_SIZE: self.int("MAX_INSERT_SIZE"),
                EXPECTED_PAIR_ORIENTATIONS: self
                    .names("EXPECTED_PAIR_ORIENTATIONS")
                    .iter()
                    .map(|v| PairOrientation::valueOf(v))
                    .collect::<Result<_, _>>()?,
                ADAPTER_SEQUENCE: self.names("ADAPTER_SEQUENCE"),
                METRIC_ACCUMULATION_LEVEL: self.levels()?,
                IS_BISULFITE_SEQUENCED: self.flag("IS_BISULFITE_SEQUENCED"),
                COLLECT_ALIGNMENT_INFORMATION: self.flag("COLLECT_ALIGNMENT_INFORMATION"),
                collector: None,
                headers: self.headers(),
            }),
            Program::CollectInsertSizeMetrics => Box::new(CollectInsertSizeMetrics {
                INPUT: input,
                OUTPUT: output,
                Histogram_FILE: self.text("Histogram_FILE"),
                DEVIATIONS: self.number("DEVIATIONS"),
                HISTOGRAM_WIDTH: self.nullable_int("HISTOGRAM_WIDTH"),
                MIN_HISTOGRAM_WIDTH: self.nullable_int("MIN_HISTOGRAM_WIDTH"),
                // The value is a float, so the conversion is exact.
                MINIMUM_PCT: self.number("MINIMUM_PCT") as f32,
                METRIC_ACCUMULATION_LEVEL: self.levels()?,
                INCLUDE_DUPLICATES: self.flag("INCLUDE_DUPLICATES"),
                multiCollector: None,
                headers: self.headers(),
            }),
            Program::QualityScoreDistribution => Box::new(QualityScoreDistribution::new(
                cycle(),
                self.flag("INCLUDE_NO_CALLS"),
            )),
            Program::MeanQualityByCycle => Box::new(MeanQualityByCycle::new(cycle())),
            Program::CollectBaseDistributionByCycle => {
                Box::new(CollectBaseDistributionByCycle::new(cycle()))
            }
            Program::CollectGcBiasMetrics => Box::new(CollectGcBiasMetrics {
                OUTPUT: output,
                CHART_OUTPUT: self.text("CHART_OUTPUT"),
                SUMMARY_OUTPUT: self.text("SUMMARY_OUTPUT"),
                REFERENCE_SEQUENCE: self.reference.as_deref(),
                SCAN_WINDOW_SIZE: self.int("SCAN_WINDOW_SIZE"),
                MINIMUM_GENOME_FRACTION: self.number("MINIMUM_GENOME_FRACTION"),
                METRIC_ACCUMULATION_LEVEL: self.levels()?,
                IS_BISULFITE_SEQUENCED: self.flag("IS_BISULFITE_SEQUENCED"),
                ALSO_IGNORE_DUPLICATES: self.flag("ALSO_IGNORE_DUPLICATES"),
                multiCollector: None,
                reference: None,
                details: self.headers(),
                summary: self.headers(),
            }),
            Program::RnaSeqMetrics => Box::new(CollectRnaSeqMetrics {
                INPUT: input,
                OUTPUT: output,
                REF_FLAT: self.text("REF_FLAT"),
                RIBOSOMAL_INTERVALS: self.text("RIBOSOMAL_INTERVALS"),
                // The collector compares the value with the other two constants only, so null
                // has the same effect as this one.
                STRAND_SPECIFICITY: match self.value("STRAND_SPECIFICITY") {
                    Setting::Constant(name) => StrandSpecificity::valueOf(name)?,
                    _ => StrandSpecificity::SECOND_READ_TRANSCRIPTION_STRAND,
                },
                MINIMUM_LENGTH: self.int("MINIMUM_LENGTH"),
                CHART_OUTPUT: self.text("CHART_OUTPUT"),
                IGNORE_SEQUENCE: self.names("IGNORE_SEQUENCE"),
                RRNA_FRAGMENT_PERCENTAGE: self.number("RRNA_FRAGMENT_PERCENTAGE"),
                METRIC_ACCUMULATION_LEVEL: self.levels()?,
                END_BIAS_BASES: self.int("END_BIAS_BASES"),
                collector: None,
                plotSubtitle: String::new(),
                file: self.headers(),
            }),
            Program::CollectSequencingArtifactMetrics => {
                Box::new(CollectSequencingArtifactMetrics::new(
                    ArtifactOptions {
                        // Only the text of the path is used, for which Java inserts "null".
                        output: output.unwrap_or("null"),
                        intervals: self.text("INTERVALS"),
                        db_snp: self.text("DB_SNP"),
                        min_quality: self.int("MINIMUM_QUALITY_SCORE"),
                        min_mapping: self.int("MINIMUM_MAPPING_QUALITY"),
                        min_insert: self.int("MINIMUM_INSERT_SIZE"),
                        max_insert: self.int("MAXIMUM_INSERT_SIZE"),
                        unpaired: self.flag("INCLUDE_UNPAIRED"),
                        duplicates: self.flag("INCLUDE_DUPLICATES"),
                        include_non_pf: self.flag("INCLUDE_NON_PF_READS"),
                        tandem: self.flag("TANDEM_READS"),
                        use_oq: self.flag("USE_OQ"),
                        size: self.int("CONTEXT_SIZE"),
                        contexts: self.names("CONTEXTS_TO_PRINT").to_vec(),
                        extension: self.text("FILE_EXTENSION").unwrap_or_default(),
                    },
                    self.headers(),
                    &self.interval_list,
                ))
            }
            Program::CollectQualityYieldMetrics => Box::new(CollectQualityYieldMetrics {
                output,
                headers: self.headers(),
                original: self.flag("USE_ORIGINAL_QUALITIES"),
                secondary: self.flag("INCLUDE_SECONDARY_ALIGNMENTS"),
                supplementary: self.flag("INCLUDE_SUPPLEMENTAL_ALIGNMENTS"),
                flow: self.flag("FLOW_MODE"),
                collector: None,
            }),
        })
    }
}
impl Settings {
    fn value(&self, name: &str) -> &Setting {
        let mut values = self.values.iter();
        match values.find(|(key, _)| key == name) {
            Some((_, value)) => value,
            None => panic!("{} has no field {name}", self.kind),
        }
    }
    /// The path or text of a field, or `None` for null.
    fn text(&self, name: &str) -> Option<&str> {
        match self.value(name) {
            Setting::Text(text) => Some(text),
            _ => None,
        }
    }
    fn flag(&self, name: &str) -> bool {
        matches!(self.value(name), Setting::Boolean(true))
    }
    fn number(&self, name: &str) -> f64 {
        match self.value(name) {
            Setting::Integer(value) => f64::from(*value),
            Setting::Number(value) => *value,
            _ => 0.0,
        }
    }
    fn nullable_int(&self, name: &str) -> Option<i32> {
        match self.value(name) {
            Setting::Integer(value) => Some(*value),
            _ => None,
        }
    }
    /// The parsers never store null in a primitive field.
    fn int(&self, name: &str) -> i32 {
        self.nullable_int(name).unwrap_or_default()
    }
    fn names(&self, name: &str) -> &[String] {
        match self.value(name) {
            Setting::Names(names) => names,
            _ => &[],
        }
    }
    fn levels(&self) -> NativeResult<Vec<Level>> {
        let names = self.names("METRIC_ACCUMULATION_LEVEL").iter();
        Ok(names
            .map(|name| Level::valueOf(name))
            .collect::<Result<_, _>>()?)
    }
    fn headers(&self) -> MetricsFile<i32> {
        let mut file = MetricsFile::new();
        for header in &self.headers {
            file.addHeader(header.clone());
        }
        file
    }
}
pub struct CollectMultipleMetrics {
    pub INPUT: String,
    pub OUTPUT: Option<String>,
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
            OUTPUT: None,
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
            if r.runningInGatkLiteDocker()? {
                errors.push("Histogram files cannot be written because that requires R, which is not available in the GATK Lite Docker image.".to_owned());
            }
            if let Err(e) = r.executeFromClasspath(
                Some(&JStr::from("picard/analysis/checkRInstallation.R")),
                Some(&[]),
            ) {
                if !exceptions::is_subclass(e.class(), "htsjdk.samtools.SAMException") {
                    return Err(e.into());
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
            null(r#"Cannot invoke "java.util.Set.clear()" because "this.programsToRun" is null"#)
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
    // Equivalence: EQP-METRIC-BATCHES
    pub fn doWork(&mut self) -> NativeResult<i32> {
        let mut extra = Self::processAdditionalArguments(self.EXTRA_ARGUMENT.as_deref())?;
        let programs = self.programsToRun.as_ref().ok_or_else(|| {
            null(r#"Cannot invoke "java.util.Set.iterator()" because "this.programsToRun" is null"#)
        })?;
        let set = |values: Vec<Value>| {
            let values = Collection::new(CollectionClass::HashSet, values);
            Rc::new(RefCell::new(values))
        };
        let names: Vec<_> = Level::values().iter().map(|v| v.name()).collect();
        let level = EnumClass::plain("MetricAccumulationLevel", &names);
        let levels = self
            .METRIC_ACCUMULATION_LEVEL
            .iter()
            .map(|v| Value::Enum(level.clone(), v.ordinal() as usize))
            .collect();
        let ignored = self.IGNORE_SEQUENCE.iter().cloned().map(Value::String);
        let params = Parameters {
            outbase: self.OUTPUT.clone(),
            outext: self.FILE_EXTENSION.clone().unwrap_or_default(),
            input: self.INPUT.clone(),
            reference: self.REFERENCE_SEQUENCE.clone(),
            metricAccumulationLevel: set(levels),
            dbSnp: self.DB_SNP.clone(),
            intervals: self.INTERVALS.clone(),
            refflat: self.REF_FLAT.clone(),
            ignoreSequence: set(ignored.collect()),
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
            if params.metricAccumulationLevel.borrow().to_string() != "[ALL_READS]"
                && !program.supportsMetricAccumulationLevel()
            {
                lifecycle::log("CollectMultipleMetrics").warn([format!(
                    "The {program} program does not support a metric accumulation level, but METRIC_ACCUMULATION_LEVEL was overridden in the command line. {program} will be run against the entire input."
                )]);
            }
            let mut child = program.makeInstanceWithUnpaired(&params, self.INCLUDE_UNPAIRED)?;
            if let Some(kind) = program.program()
                && let Some(idx) = extra.iter().position(|(k, _)| *k == kind)
            {
                let (_, args) = extra.remove(idx);
                if let Instance::Builtin(job) = &mut child {
                    job.parse(&args, &mut self.use_legacy_parser)?;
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
        let mut scan = SinglePassSamProgram {
            input: &self.INPUT,
            io: self.io.clone(),
            assume_sorted: self.ASSUME_SORTED,
            stop_after: i64::from(self.STOP_AFTER),
        };
        scan.setReferenceSequence(self.REFERENCE_SEQUENCE.as_deref());
        let settings: Vec<_> = instances
            .iter()
            .filter_map(|child| match child {
                Instance::Builtin(job) => Some(job.settings(&self.headers)),
                Instance::Custom(_) => None,
            })
            .collect();
        // See EQP-METRIC-BATCHES
        // Keep the dedicated collector threads for mixed and non-BAM
        // scans. For a batchable set the owner sets up and finishes the
        // programs, and each pool job calls them all on the same records.
        let together = ruhtsjdk::htsjdk::samtools::util::parallelism::threads() > 1
            && self.io.policy != "LENIENT"
            && self.INPUT.to_ascii_lowercase().ends_with(".bam")
            && settings.iter().all(|s| {
                s.kind != Program::CollectSequencingArtifactMetrics
                    || s.text("INTERVALS").is_none()
                        && s.text("DB_SNP").is_none()
                        && s.int("CONTEXT_SIZE") <= 2
            });
        if settings.len() == instances.len() && !together {
            scan.makeItSoFrom(&settings)?;
            return Ok(0);
        }
        // An external collector stays on this thread, and so do the others.
        let mut settings = settings.iter();
        let mut jobs = Vec::with_capacity(instances.len());
        for child in &mut instances {
            jobs.push(match child {
                Instance::Custom(job) => Active::Custom(job.as_mut()),
                Instance::Builtin(_) => {
                    let settings = settings.next().expect("one for each builtin program");
                    Active::Owned(settings.collector()?)
                }
            });
        }
        let mut collectors: Vec<_> = jobs.iter_mut().map(Active::collector).collect();
        scan.makeItSo(&mut SameThread(&mut collectors))?;
        Ok(0)
    }
    fn processAdditionalArguments(
        arguments: Option<&[String]>,
    ) -> NativeResult<Vec<(Program, Vec<String>)>> {
        let mut result: Vec<(Program, Vec<String>)> = Vec::new();
        let arguments = arguments.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.List.iterator()" because "arguments" is null"#)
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

#[cfg(test)]
mod tests {
    use super::*;
    use std::process::Command;

    /// A collector that prints in `acceptRead` must say so in `printsInAcceptRead`. A line that is
    /// new here and comes from `acceptRead` tells that another collector needs this.
    #[test]
    fn only_the_gc_bias_collector_prints_while_it_reads() {
        const CHILD: &str = "RUPICARD_TEST_PRINTS";
        if let Some(directory) = std::env::var_os(CHILD) {
            let path = |name: &str| format!("{}/{name}", directory.to_string_lossy());
            let mut tool = CollectMultipleMetrics {
                INPUT: path("in.sam"),
                OUTPUT: Some(path("out")),
                REFERENCE_SEQUENCE: Some(path("ref.fa")),
                PROGRAM: Program::VALUES.to_vec(),
                REF_FLAT: Some(path("genes.txt")),
                EXTRA_ARGUMENT: Some(Vec::new()),
                DO_NOT_CREATE_PLOTS: true,
                ..Default::default()
            };
            tool.io.reference = Some(path("ref.fa").into());
            assert_eq!(tool.customCommandLineValidation().unwrap(), None);
            assert_eq!(tool.doWork().unwrap(), 0);
            return;
        }
        let directory = std::env::temp_dir().join(format!("rupicard-print-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let bases = "ACGTTGCAAC".repeat(100);
        // The third read has no bases.
        let mut sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:one\tLN:1000\n".to_owned();
        for (name, flag, seq) in [
            ("a", 0, &bases[..50]),
            ("b", 16, &bases[..50]),
            ("c", 256, "*"),
        ] {
            let qualities = if seq == "*" { "*" } else { &"I".repeat(50) };
            sam += &format!("{name}\t{flag}\tone\t101\t60\t50M\t*\t0\t0\t{seq}\t{qualities}\n");
        }
        let gene = "gene\ttranscript\tone\t+\t50\t400\t60\t390\t1\t50,\t400,\n";
        for (name, text) in [
            ("in.sam", sam.as_str()),
            ("ref.fa", &format!(">one\n{bases}\n")),
            ("ref.fa.fai", "one\t1000\t5\t1000\t1001\n"),
            ("ref.dict", "@HD\tVN:1.6\n@SQ\tSN:one\tLN:1000\n"),
            ("genes.txt", gene),
        ] {
            std::fs::write(directory.join(name), text).unwrap();
        }
        let child = Command::new(std::env::current_exe().unwrap())
            .args([
                "only_the_gc_bias_collector_prints_while_it_reads",
                "--nocapture",
            ])
            .env(CHILD, &directory)
            .output()
            .unwrap();
        let files = std::fs::read_dir(&directory).unwrap().count();
        std::fs::remove_dir_all(&directory).unwrap();
        let printed = String::from_utf8_lossy(&child.stderr);
        assert!(child.status.success(), "{printed}");
        assert!(files > 15, "{files}");
        let lines: Vec<_> = printed
            .lines()
            .map(|line| line.splitn(3, '\t').nth(2).unwrap_or(line))
            .collect();
        let expected = [
            "CollectRnaSeqMetrics\tLoaded 1 genes.",
            "GcBiasMetricsCollector\tOmitting read c with '*' in SEQ field.",
            // `finish` prints these.
            "CollectInsertSizeMetrics\tAll data categories were discarded because they contained < 0.05 of the total aligned paired data.",
            "CollectInsertSizeMetrics\tTotal mapped pairs in all categories: 0.0",
        ];
        assert_eq!(lines, expected);
    }
}
