//! Port of `picard/analysis/CollectMultipleMetrics.java` (owner: T14).
//!
//! The supported PROGRAM set retains the defaults. Use the order from
//! Barclay's actual LinkedHashSet for setup, each record and finish.

use super::alignment_summary_metrics_collector::{Group, Settings};
use super::artifacts::collect_sequencing_artifact_metrics::Collector as Artifacts;
use super::base_distribution_by_cycle_metrics::{self as bean, BaseDistributionByCycleMetrics};
use super::collect_alignment_summary_metrics::CLASS as ALIGN;
use super::collect_gc_bias_metrics::Collector as Gc;
use super::collect_rna_seq_metrics::Collector as Rna;
use super::directed::insert_size_metrics_collector as insert;
use super::histogram_generator::HistogramGenerator;
use super::single_pass_sam_program::{Metrics, ReadError, boolean};
use crate::helpers::hts_metrics2::{Groups, Pass, Report, pair_error};
use crate::helpers::hts_metrics3::{bounds, check_dictionary, integer};
use crate::helpers::hts_records::{self, Progress, exception, field};
use crate::picard::cmdline::command_line_program::{Clp, Program, check_r_installation};
use crate::picard::picard_exception::picard_exception;
use crate::picard::util::r_executor::{self, Process};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMRecord, SamReader, SamReaderFactory, SortOrder, ValidationStringency,
    reference::ReferenceSequenceFileWalker, util::SequenceUtil,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{
    arguments::{self, Target},
    bytes,
    runtime::{self, Level},
};
use std::collections::BTreeMap;

const CLASS: &str = "picard.analysis.CollectMultipleMetrics";
const INSERT: &str = "picard.analysis.CollectInsertSizeMetrics";
const BASES: &str = "picard.analysis.CollectBaseDistributionByCycle";
const MEAN: &str = "picard.analysis.MeanQualityByCycle";
const DIST: &str = "picard.analysis.QualityScoreDistribution";
const GC: &str = "picard.analysis.CollectGcBiasMetrics";
const ARTIFACTS: &str = "picard.analysis.artifacts.CollectSequencingArtifactMetrics";

#[derive(Default)]
pub struct CollectMultipleMetrics {
    programs: Vec<String>,
}

impl<T: Transport> Program<T> for CollectMultipleMetrics {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        let Value::List(items) = field(clp, CLASS, "PROGRAM")? else {
            return Err(Fault::Internal("missing PROGRAM".into()));
        };
        self.programs.clear();
        for item in items {
            let Value::Enum { name, .. } = item else {
                return Err(Fault::Internal("invalid PROGRAM".into()));
            };
            self.programs.push(name.to_string_lossy());
        }
        let mut errors = vec![];
        if self.programs.is_empty() {
            errors.push(Some(JavaString::of("No programs specified with PROGRAM")));
        }
        let plot = !boolean(clp, CLASS, "DO_NOT_CREATE_PLOTS")?;
        if plot && r_executor::running_in_gatk_lite_docker(clp.ch)? {
            errors.push(Some(JavaString::of("Histogram files cannot be written because that requires R, which is not available in the GATK Lite Docker image.")));
        }
        if !check_r_installation(clp.ch, &mut Process, plot)? {
            errors.push(Some(JavaString::of(
                "R is not installed on this machine. It is required for creating the chart.",
            )));
        }
        Ok((!errors.is_empty()).then_some(errors))
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        for name in &self.programs {
            if name == "RnaSeqMetrics" && field(clp, CLASS, "REF_FLAT")? == Value::Null {
                return Err(picard_exception(
                    clp.ch,
                    &JavaString::of(
                        "The RnaSeqMetrics program needs a gene annotations file, please set REF_FLAT in the command line",
                    ),
                ));
            }
            if matches!(
                name.as_str(),
                "CollectGcBiasMetrics" | "CollectSequencingArtifactMetrics"
            ) && clp.reference_sequence.is_none()
            {
                return Err(picard_exception(
                    clp.ch,
                    &JavaString::of(&format!(
                        "The {name} program needs a REF Sequence, please set REFERENCE_SEQUENCE in the command line"
                    )),
                ));
            }
        }
        let Value::Str(prefix) = field(clp, CLASS, "OUTPUT")? else {
            return Err(Fault::Internal("missing output prefix".into()));
        };
        let ext = match field(clp, CLASS, "FILE_EXTENSION")? {
            Value::Str(s) => s.to_string_lossy(),
            _ => String::new(),
        };
        let files = Files {
            prefix,
            ext,
            charts: !boolean(clp, CLASS, "DO_NOT_CREATE_PLOTS")?,
            unpaired: boolean(clp, CLASS, "INCLUDE_UNPAIRED")?,
        };
        const BASE: &str = "picard.analysis.SinglePassSamProgram";
        let input = JavaString::of(&hts_records::file(clp, CLASS, "INPUT")?);
        let assume = boolean(clp, CLASS, "ASSUME_SORTED")?;
        let stop = i64::from(integer(clp, CLASS, "STOP_AFTER")?);
        let validation =
            ValidationStringency::valueOf(&hts_records::common(clp)?.validation_stringency)
                .map_err(Fault::Internal)?;
        let mut factory = SamReaderFactory::makeDefault();
        factory.setValidationStringency(validation);
        if let Some(path) = &clp.reference_sequence {
            factory
                .referenceSequence(path.to_string_lossy())
                .map_err(|e| exception(clp.ch, e.className(), e.getMessage()))?;
        }
        let mut reader = factory
            .open(input.to_string_lossy())
            .map_err(|e| exception(clp.ch, e.className(), e.getMessage()))?;
        let header = reader
            .getFileHeader()
            .ok_or_else(|| Fault::Internal("missing header".into()))?;
        let mut walker = if let Some(path) = &clp.reference_sequence {
            let walker =
                ReferenceSequenceFileWalker::fromFile(path.to_string_lossy()).map_err(|e| {
                    exception(clp.ch, e.getClassName(), e.getMessage().map(str::to_owned))
                })?;
            check_dictionary(clp.ch, header, &walker, &input, path)?;
            Some(walker)
        } else {
            None
        };
        let sort = header.getSortOrder();
        if sort != SortOrder::coordinate {
            if !assume {
                let path = runtime::file_absolute_path(clp.ch, &input)?;
                return Err(picard_exception(
                    clp.ch,
                    &JavaString::of(&format!(
                        "File {path} should be coordinate sorted but the header says the sort order is {sort}. If you believe the file to be coordinate sorted you may pass ASSUME_SORTED=true"
                    )),
                ));
            }
            runtime::log(
                clp.ch,
                BASE,
                runtime::Level::Warning,
                None,
                &[Value::str(&format!(
                    "File reports sort order '{sort}', assuming it's coordinate sorted anyway."
                ))],
            )?;
        }

        let subtitle = match header.getReadGroups() {
            [group] => group.getLibrary().unwrap_or_default().to_owned(),
            _ => String::new(),
        };
        let mut collectors = Vec::new();
        for name in &self.programs {
            collectors.push(files.setup(clp, header, &input, name)?);
        }
        let mut progress = Progress::new(clp.ch)?;
        for result in reader
            .iterator()
            .map_err(|e| hts_records::read_error(clp.ch, e))?
        {
            let rec = result.map_err(|e| hts_records::read_error(clp.ch, e))?;
            let bases = if let Some(w) = &mut walker {
                let i = rec
                    .getReferenceIndex()
                    .map_err(|e| pair_error(clp.ch, e.into()))?;
                if i == -1 {
                    None
                } else {
                    Some(
                        w.get(i)
                            .map_err(|e| {
                                exception(
                                    clp.ch,
                                    e.getClassName(),
                                    e.getMessage().map(str::to_owned),
                                )
                            })?
                            .getBases(),
                    )
                }
            } else {
                None
            };

            for child in &mut collectors {
                child.collector.accept(clp.ch, &rec, bases)?;
            }
            progress.record(clp.ch, BASE, "Processed", &rec)?;
            // NULL is refused, so there is always a default collector
            // interested in reads with no reference.
            if stop > 0 && progress.count >= stop {
                break;
            }
        }
        let _ = reader.close();
        for child in collectors {
            child.finish(clp, &input, &subtitle)?;
        }
        Ok(0)
    }
}

// Use the same default argument carriers as the standalone collectors.
// Only the Rust collectors receive the records.
fn with_defaults<T: Transport, R>(
    clp: &mut Clp<'_, T>,
    class: &str,
    overrides: &[(&str, Value)],
    setup: impl FnOnce(&mut Clp<'_, T>) -> Result<R, Fault>,
) -> Result<R, Fault> {
    let child = arguments::new_object(clp.ch, class)?;
    let parent = std::mem::replace(&mut clp.carrier, child);
    let result = overrides
        .iter()
        .try_for_each(|(name, value)| {
            arguments::field_set(clp.ch, Target::Object(child), class, name, value)
        })
        .and_then(|()| setup(clp));
    clp.carrier = parent;
    runtime::release(clp.ch, child.0)?;
    result
}

struct Files {
    prefix: JavaString,
    ext: String,
    charts: bool,
    unpaired: bool,
}
struct Child {
    output: JavaString,
    chart: Option<JavaString>,
    collector: Collector,
}
enum Collector {
    Alignment(Settings, Box<Group>),
    Inserts(insert::Settings, Groups<insert::Unit>),
    Quality(Quality),
    Gc(Box<Gc>),
    Rna(Box<Rna>),
    Artifacts(Box<Artifacts>),
}

impl Files {
    fn metric(&self, suffix: &str) -> JavaString {
        JavaString::of(&format!("{}.{suffix}{}", self.prefix, self.ext))
    }
    fn plot(&self, suffix: &str) -> Option<JavaString> {
        self.charts
            .then(|| JavaString::of(&format!("{}.{suffix}.pdf", self.prefix)))
    }
    fn setup<T: Transport>(
        &self,
        clp: &mut Clp<'_, T>,
        header: &SAMFileHeader,
        input: &JavaString,
        name: &str,
    ) -> Result<Child, Fault> {
        let (metric, pdf) = match name {
            "CollectAlignmentSummaryMetrics" => {
                ("alignment_summary_metrics", "read_length_histogram")
            }
            "CollectBaseDistributionByCycle" => (
                "base_distribution_by_cycle_metrics",
                "base_distribution_by_cycle",
            ),
            "CollectInsertSizeMetrics" => ("insert_size_metrics", "insert_size_histogram"),
            "QualityScoreDistribution" => ("quality_distribution_metrics", "quality_distribution"),
            "MeanQualityByCycle" => ("quality_by_cycle_metrics", "quality_by_cycle"),
            "CollectQualityYieldMetrics" => ("quality_yield_metrics", ""),
            "RnaSeqMetrics" => ("rna_metrics", "rna_coverage"),
            "CollectGcBiasMetrics" => ("gc_bias.detail_metrics", "gc_bias"),
            "CollectSequencingArtifactMetrics" => ("", ""),
            _ => return Err(Fault::Internal(format!("unrouted program {name}"))),
        };
        let output = if metric.is_empty() {
            self.prefix.clone()
        } else {
            self.metric(metric)
        };
        let chart = if pdf.is_empty() { None } else { self.plot(pdf) };
        if matches!(
            name,
            "CollectAlignmentSummaryMetrics"
                | "CollectInsertSizeMetrics"
                | "QualityScoreDistribution"
                | "CollectQualityYieldMetrics"
        ) {
            bytes::assert_file_is_writable(clp.ch, &output)?;
        }
        if name != "CollectGcBiasMetrics"
            && let Some(p) = &chart
        {
            bytes::assert_file_is_writable(clp.ch, p)?;
        }
        let collector = match name {
            "CollectAlignmentSummaryMetrics" => {
                if header.getSequenceDictionary().isEmpty() {
                    let path = runtime::file_absolute_path(clp.ch, input)?;
                    runtime::log(
                        clp.ch,
                        ALIGN,
                        Level::Warning,
                        None,
                        &[Value::str(&format!(
                            "{path} has no sequence dictionary. If any reads in the file are aligned, then alignment summary metrics collection will fail."
                        ))],
                    )?;
                }
                let settings = with_defaults(clp, ALIGN, &[], |child| Settings::new(child))?;
                if clp.reference_sequence.is_none() && settings.align {
                    runtime::log(
                        clp.ch,
                        ALIGN,
                        Level::Warning,
                        None,
                        &[Value::str(
                            "Without a REFERENCE_SEQUENCE, metrics pertaining to mismatch rates will not be collected!",
                        )],
                    )?;
                }
                Collector::Alignment(settings, Box::default())
            }
            "CollectInsertSizeMetrics" => Collector::Inserts(
                insert::Settings {
                    minimum: 0.05,
                    width: None,
                    min_width: None,
                    deviations: 10.,
                    duplicates: false,
                },
                Groups::new(clp, CLASS, header)?,
            ),
            "CollectBaseDistributionByCycle" => {
                Collector::Quality(Quality::Bases(Default::default(), false))
            }
            "MeanQualityByCycle" => Collector::Quality(Quality::Means(Default::default(), false)),
            "QualityScoreDistribution" => {
                Collector::Quality(Quality::Distribution(Box::new([[0; 128]; 2])))
            }
            "CollectQualityYieldMetrics" => Collector::Quality(Quality::Yield(Default::default())),
            "RnaSeqMetrics" => Collector::Rna(Box::new(Rna::setup_multiple(
                clp,
                header,
                input,
                chart.clone(),
            )?)),
            "CollectGcBiasMetrics" => {
                let mut fields = vec![(
                    "SUMMARY_OUTPUT",
                    Value::File(self.metric("gc_bias.summary_metrics")),
                )];
                if let Some(p) = &chart {
                    fields.push(("CHART_OUTPUT", Value::File(p.clone())));
                }
                Collector::Gc(Box::new(with_defaults(clp, GC, &fields, |child| {
                    Gc::setup(child, header, input, &output)
                })?))
            }
            "CollectSequencingArtifactMetrics" => {
                let fields = [
                    ("FILE_EXTENSION", Value::str(&self.ext)),
                    ("INCLUDE_UNPAIRED", Value::Bool(self.unpaired)),
                ];
                Collector::Artifacts(Box::new(with_defaults(clp, ARTIFACTS, &fields, |child| {
                    Artifacts::setup(child, header, input, &output)
                })?))
            }
            _ => return Err(Fault::Internal(format!("unrouted program {name}"))),
        };
        Ok(Child {
            output,
            chart,
            collector,
        })
    }
}

impl Collector {
    fn accept<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        r: &SAMRecord,
        reference: Option<&[u8]>,
    ) -> Result<(), Fault> {
        match self {
            Self::Alignment(settings, group) => {
                if !r.isSecondaryOrSupplementary() {
                    group.add(&settings.measure(ch, r, reference)?);
                }
                Ok(())
            }
            Self::Inserts(settings, groups) => {
                settings.accept(groups, r).map_err(|e| pair_error(ch, e))
            }
            Self::Rna(rna) => rna.accept(ch, r, reference),
            Self::Gc(gc) => gc.accept(ch, r, reference),
            Self::Artifacts(art) => art.accept(ch, r, reference),
            Self::Quality(q) => q.accept(r).map_err(|e| match e {
                ReadError::Record(err) => exception(
                    ch,
                    err.className(),
                    err.getMessageOrNull().map(str::to_owned),
                ),
                ReadError::Bounds(i, n) => bounds(ch, i as usize, n),
            }),
        }
    }
}

impl Child {
    fn finish<T: Transport>(
        self,
        clp: &mut Clp<'_, T>,
        input: &JavaString,
        subtitle: &str,
    ) -> Result<(), Fault> {
        let Self {
            output,
            chart,
            collector,
        } = self;
        let (script, failure, library) = match collector {
            Collector::Rna(rna) => return rna.finish(clp, &output),
            Collector::Gc(gc) => return gc.finish(clp, &output),
            Collector::Artifacts(art) => return art.finish(clp, &output),
            Collector::Alignment(settings, group) => {
                let mut report = Report::default();
                group.emit(clp.ch, &mut report, &[None, None, None], settings.align)?;
                group.histograms(&mut report);
                let empty = report.histograms.iter().all(|(_, h)| h.isEmpty());
                report.write(
                    clp,
                    &output,
                    "picard.analysis.AlignmentSummaryMetrics",
                    super::alignment_summary_metrics::COLUMNS,
                    "READ_LENGTH",
                )?;
                if chart.is_some() && empty {
                    runtime::log(
                        clp.ch,
                        ALIGN,
                        Level::Warning,
                        None,
                        &[Value::str("No Read length histograms to plot.")],
                    )?;
                    return Ok(());
                }
                ("readLengthDistribution.R", None, false)
            }
            Collector::Inserts(settings, groups) => {
                let mut report = Report::default();
                let mut total = 0.;
                for (labels, unit) in groups.units() {
                    total = unit
                        .emit(&settings, labels, &mut report)
                        .map_err(Fault::Internal)?;
                }
                if report.histograms.is_empty() {
                    runtime::log(
                        clp.ch,
                        INSERT,
                        Level::Warning,
                        None,
                        &[
                            Value::str(
                                "All data categories were discarded because they contained < ",
                            ),
                            Value::Float(settings.minimum.to_bits()),
                            Value::str(" of the total aligned paired data."),
                        ],
                    )?;
                    runtime::log(
                        clp.ch,
                        INSERT,
                        Level::Warning,
                        None,
                        &[
                            Value::str("Total mapped pairs in all categories: "),
                            Value::double(total),
                        ],
                    )?;
                    return Ok(());
                }
                report.write(
                    clp,
                    &output,
                    "picard.analysis.InsertSizeMetrics",
                    super::insert_size_metrics::COLUMNS,
                    "insert_size",
                )?;
                ("insertSizeHistogram.R", None, false)
            }
            Collector::Quality(q) => {
                let Some((class, script, failure, seen)) = q.write(clp, &output)? else {
                    return Ok(());
                };
                if !seen && (chart.is_some() || class == BASES) {
                    runtime::log(
                        clp.ch,
                        class,
                        Level::Warning,
                        None,
                        &[Value::str(
                            "No valid bases found in input file. No plot will be produced.",
                        )],
                    )?;
                    return Ok(());
                }
                (script, Some(failure), true)
            }
        };
        if let Some(path) = chart {
            let mut args = vec![
                runtime::file_absolute_path(clp.ch, &output)?,
                JavaString::of(
                    &runtime::file_absolute_path(clp.ch, &path)?
                        .to_string_lossy()
                        .replace('%', "%%"),
                ),
                bytes::file_name(clp.ch, input)?,
            ];
            if library {
                args.push(JavaString::of(subtitle));
            }
            let resource = format!("picard/analysis/{script}");
            let code = r_executor::execute_from_classpath(clp.ch, &mut Process, &resource, &args)?;
            if code != 0 {
                let label = failure.unwrap_or(&resource);
                return Err(picard_exception(
                    clp.ch,
                    &JavaString::of(&format!("R script {label} failed with return code {code}")),
                ));
            }
        }
        Ok(())
    }
}

// The standalone quality collectors are private to their command modules.
// With no EXTRA_ARGUMENT their four default filters agree. Reuse the
// histogram generator, bean and Metrics sink at the same points.
enum Quality {
    Bases([Vec<[i64; 5]>; 2], bool),
    Means([HistogramGenerator; 2], bool),
    Distribution(Box<[[i64; 128]; 2]>),
    Yield([Yield; 2]),
}
#[derive(Default)]
struct Yield {
    reads: i64,
    bases: i64,
    q20: i64,
    q30: i64,
    sum: i64,
}

type Plot = (&'static str, &'static str, &'static str, bool);

impl Quality {
    fn accept(&mut self, r: &SAMRecord) -> Result<(), ReadError> {
        if r.isSecondaryOrSupplementary() {
            return Ok(());
        }
        let quals = r.getBaseQualities().unwrap_or_default();
        match self {
            Self::Bases(ends, seen) => {
                let Some(bases) = r.getReadBases() else {
                    return Ok(());
                };
                *seen = true;
                let end = &mut ends[usize::from(r.getReadPairedFlag() && r.getSecondOfPairFlag()?)];
                if end.len() < bases.len() {
                    end.resize(bases.len(), [0; 5]);
                }
                for (pos, b) in bases.iter().enumerate() {
                    let cycle = if r.getReadNegativeStrandFlag() {
                        bases.len() - 1 - pos
                    } else {
                        pos
                    };
                    let i = match b.to_ascii_uppercase() {
                        b'A' => 0,
                        b'C' => 1,
                        b'G' => 2,
                        b'T' => 3,
                        _ => 4,
                    };
                    end[cycle][i] = end[cycle][i].wrapping_add(1);
                }
            }
            Self::Means([q, oq], seen) => {
                *seen = true;
                q.add(r, quals)?;
                if let Some(orig) = r.getOriginalBaseQualities()? {
                    oq.add(r, &orig)?;
                }
            }
            Self::Distribution(counts) => {
                let bases = r.getReadBases().unwrap_or_default();
                let orig = r.getOriginalBaseQualities()?;
                for (i, &q) in quals.iter().enumerate() {
                    if SequenceUtil::isNoCall(
                        *bases
                            .get(i)
                            .ok_or(ReadError::Bounds(i as i32, bases.len()))?,
                    ) {
                        continue;
                    }
                    increment(&mut counts[0], q)?;
                    if let Some(oq) = &orig {
                        increment(
                            &mut counts[1],
                            *oq.get(i).ok_or(ReadError::Bounds(i as i32, oq.len()))?,
                        )?;
                    }
                }
            }
            Self::Yield(totals) => {
                let orig = r.getOriginalBaseQualities()?;
                let scores = orig.as_deref().unwrap_or(quals);
                let n = if r.getReadFailsVendorQualityCheckFlag() {
                    1
                } else {
                    2
                };
                for row in &mut totals[..n] {
                    row.reads = row.reads.wrapping_add(1);
                    row.bases = row.bases.wrapping_add(i64::from(r.getReadLength()));
                    for &q in scores {
                        let q = q as i8;
                        row.sum = row.sum.wrapping_add(i64::from(q));
                        row.q20 = row.q20.wrapping_add(i64::from(q >= 20));
                        row.q30 = row.q30.wrapping_add(i64::from(q >= 30));
                    }
                }
            }
        }
        Ok(())
    }
    fn write<T: Transport>(
        self,
        clp: &mut Clp<'_, T>,
        output: &JavaString,
    ) -> Result<Option<Plot>, Fault> {
        let mut metrics = Metrics::open(clp, output)?;
        Ok(Some(match self {
            Self::Bases(ends, seen) => {
                if ends.iter().any(|end| !end.is_empty()) {
                    metrics.bean(bean::CLASS, bean::COLUMNS)?;
                }
                let mut offset = 0;
                for (end, cycles) in ends.iter().enumerate() {
                    for (i, counts) in cycles.iter().enumerate() {
                        let total = counts.iter().copied().fold(0_i64, i64::wrapping_add);
                        let row = BaseDistributionByCycleMetrics {
                            read_end: (end + 1) as i32,
                            cycle: (offset + i + 1) as i32,
                            percentages: counts.map(|n| 100.0 * n as f64 / total as f64),
                        };
                        metrics.row(row.values())?;
                    }
                    offset = cycles.len();
                }
                metrics.finish_bean()?;
                (
                    BASES,
                    "baseDistributionByCycle.R",
                    "nucleotideDistributionByCycle.R",
                    seen,
                )
            }
            Self::Means([q, oq], seen) => {
                let columns = [
                    ("MEAN_QUALITY", q.means()),
                    ("MEAN_ORIGINAL_QUALITY", oq.means()),
                ];
                metrics.histograms("java.lang.Integer", "CYCLE", &columns)?;
                (MEAN, "meanQualityByCycle.R", "meanQualityByCycle.R", seen)
            }
            Self::Distribution(counts) => {
                let columns = [
                    ("COUNT_OF_Q", bins(&counts[0])),
                    ("COUNT_OF_OQ", bins(&counts[1])),
                ];
                let seen = columns.iter().any(|(_, v)| !v.is_empty());
                metrics.histograms("java.lang.Byte", "QUALITY", &columns)?;
                (
                    DIST,
                    "qualityScoreDistribution.R",
                    "qualityScoreDistribution.R",
                    seen,
                )
            }
            Self::Yield([all, pf]) => {
                metrics.bean(
                    "picard.analysis.CollectQualityYieldMetrics$QualityYieldMetrics",
                    concat!(
                        "TOTAL_READS\tPF_READS\tREAD_LENGTH\tTOTAL_BASES\tPF_BASES\t",
                        "Q20_BASES\tPF_Q20_BASES\tQ30_BASES\tPF_Q30_BASES\t",
                        "Q20_EQUIVALENT_YIELD\tPF_Q20_EQUIVALENT_YIELD"
                    ),
                )?;
                metrics.row([
                    Value::Long(all.reads),
                    Value::Long(pf.reads),
                    Value::Int(all.bases.checked_div(all.reads).unwrap_or_default() as i32),
                    Value::Long(all.bases),
                    Value::Long(pf.bases),
                    Value::Long(all.q20),
                    Value::Long(pf.q20),
                    Value::Long(all.q30),
                    Value::Long(pf.q30),
                    Value::Long(all.sum / 20),
                    Value::Long(pf.sum / 20),
                ])?;
                metrics.finish_bean()?;
                return Ok(None);
            }
        }))
    }
}
fn increment(counts: &mut [i64; 128], quality: u8) -> Result<(), ReadError> {
    let slot = counts
        .get_mut(usize::from(quality))
        .ok_or(ReadError::Bounds(i32::from(quality as i8), 128))?;
    *slot = slot.wrapping_add(1);
    Ok(())
}

fn bins(counts: &[i64; 128]) -> BTreeMap<i32, f64> {
    counts
        .iter()
        .enumerate()
        .filter(|(_, n)| **n > 0)
        .map(|(i, n)| (i as i32, *n as f64))
        .collect()
}
