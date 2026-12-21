//! Port of `picard/analysis/SinglePassSamProgram.java` (owner: U-COLLECT).
//!
//! Native collectors share one pass over an alignment stream. Legacy collectors below still use the original transport.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufWriter, Write};

use ruhtsjdk::htsjdk::samtools::{
    SAMRecord, SAMRecordError, SamReader, SortOrder, ValidationStringency,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::arguments::{self, Handle, Target};
use rupicard_spi::bytes;
use rupicard_spi::runtime::{self, Level};

use crate::picard::cmdline::command_line_program::{Clp, check_r_installation};
use crate::picard::picard_exception::{picard_exception, throwable};
use crate::picard::util::r_executor::{self, Process};

const CLASS: &str = "picard.analysis.SinglePassSamProgram";
const OUTPUT_CLASS: &str = "picard.cmdline.argumentcollections.RequiredOutputArgumentCollection";

fn field<T: Transport>(clp: &mut Clp<'_, T>, class: &str, name: &str) -> Result<Value, Fault> {
    arguments::field_get(clp.ch, Target::Object(clp.carrier), class, name)
}

pub(super) fn boolean<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
    name: &str,
) -> Result<bool, Fault> {
    match field(clp, class, name)? {
        Value::Bool(b) => Ok(b),
        v => Err(Fault::Internal(format!("{class}.{name} is {v:?}"))),
    }
}

fn output_file<T: Transport>(clp: &mut Clp<'_, T>) -> Result<JavaString, Fault> {
    let Value::Object { handle, .. } = field(clp, CLASS, "output")? else {
        return Err(Fault::Internal("missing output argument collection".into()));
    };
    let output = arguments::field_get(
        clp.ch,
        Target::Object(Handle(handle)),
        OUTPUT_CLASS,
        "OUTPUT",
    )?;
    runtime::release(clp.ch, handle)?;
    match output {
        Value::File(path) => Ok(path),
        v => Err(Fault::Internal(format!("OUTPUT is {v:?}"))),
    }
}

pub(super) struct Filters {
    aligned: bool,
    pf: bool,
}

impl Filters {
    pub(super) fn new<T: Transport>(clp: &mut Clp<'_, T>, class: &str) -> Result<Self, Fault> {
        Ok(Self {
            aligned: boolean(clp, class, "ALIGNED_READS_ONLY")?,
            pf: boolean(clp, class, "PF_READS_ONLY")?,
        })
    }

    pub(super) fn skip(&self, rec: &SAMRecord) -> bool {
        (self.pf && rec.getReadFailsVendorQualityCheckFlag())
            || (self.aligned && rec.getReadUnmappedFlag())
            || rec.isSecondaryOrSupplementary()
    }
}

/// Keep the successful per-record path entirely in Rust.
pub(super) enum ReadError {
    Record(SAMRecordError),
    Bounds(i32, usize),
}

impl From<SAMRecordError> for ReadError {
    fn from(err: SAMRecordError) -> Self {
        Self::Record(err)
    }
}

impl ReadError {
    fn raise<T: Transport>(self, ch: &mut Channel<T>) -> Fault {
        match self {
            Self::Record(err) => throwable(
                ch,
                err.className(),
                err.getMessageOrNull().map(JavaString::of).as_ref(),
                None,
            ),
            // Observed on short SEQ and OQ in QualityScoreDistribution.
            Self::Bounds(index, len) => match runtime::format(
                ch,
                "Index %d out of bounds for length %d",
                &[Value::Int(index), Value::Long(len as i64)],
            ) {
                Ok(msg) => throwable(
                    ch,
                    "java.lang.ArrayIndexOutOfBoundsException",
                    Some(&msg),
                    None,
                ),
                Err(fault) => fault,
            },
        }
    }
}

/// The three chart programs share validation. It runs even for empty input,
/// before the template installs globals and before the file checks in setup.
fn chart_path<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
) -> Result<Option<JavaString>, Fault> {
    match field(clp, class, "CHART_OUTPUT")? {
        Value::Null => Ok(None),
        Value::File(path) => Ok(Some(path)),
        _ => Err(Fault::Internal("invalid CHART_OUTPUT".into())),
    }
}

pub(super) fn validate_chart<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
    if chart_path(clp, class)?.is_none() {
        return Ok(None);
    }
    let error = if r_executor::running_in_gatk_lite_docker(clp.ch)? {
        "The histogram file cannot be written because it requires R, which is not available in the GATK Lite Docker image."
    } else if !check_r_installation(clp.ch, &mut Process, true)? {
        "R is not installed on this machine. It is required for creating the chart."
    } else {
        return Ok(None);
    };
    Ok(Some(vec![Some(JavaString::of(error))]))
}

pub(super) struct Chart {
    pub class: &'static str,
    pub script: &'static str,
    pub failure_name: &'static str,
    pub warn_without_chart: bool,
}

impl Chart {
    fn draw<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        input: &JavaString,
        output: &JavaString,
        path: &JavaString,
        subtitle: &str,
    ) -> Result<(), Fault> {
        let metrics = runtime::file_absolute_path(ch, output)?;
        let path = runtime::file_absolute_path(ch, path)?
            .to_string_exact()
            .ok_or_else(|| Fault::Internal("invalid chart path".into()))?;
        let args = [
            metrics,
            JavaString::of(&path.replace('%', "%%")),
            bytes::file_name(ch, input)?,
            JavaString::of(subtitle),
        ];
        let resource = format!("picard/analysis/{}", self.script);
        let code = r_executor::execute_from_classpath(ch, &mut Process, &resource, &args)?;
        if code != 0 {
            return Err(picard_exception(
                ch,
                &JavaString::of(&format!(
                    "R script {} failed with return code {code}",
                    self.failure_name
                )),
            ));
        }
        Ok(())
    }
}

pub(super) trait Collector: Sized {
    const CHART: Option<Chart> = None;
    fn has_plot_data(&self) -> bool {
        true
    }
    fn setup<T: Transport>(clp: &mut Clp<'_, T>, output: &JavaString) -> Result<Self, Fault>;
    fn accept(&mut self, rec: &SAMRecord) -> Result<(), ReadError>;
    fn finish<T: Transport>(self, clp: &mut Clp<'_, T>, output: &JavaString) -> Result<(), Fault>;
}

pub(super) fn run<C: Collector, T: Transport>(clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
    let Value::File(input) = field(clp, CLASS, "INPUT")? else {
        return Err(Fault::Internal("missing INPUT".into()));
    };
    let assume_sorted = boolean(clp, CLASS, "ASSUME_SORTED")?;
    let Value::Long(stop) = field(clp, CLASS, "STOP_AFTER")? else {
        return Err(Fault::Internal("missing STOP_AFTER".into()));
    };
    let common = clp
        .common
        .as_ref()
        .ok_or_else(|| Fault::Internal("missing globals".into()))?;
    let validation =
        ValidationStringency::valueOf(&common.validation_stringency).map_err(Fault::Internal)?;

    // input-cram preflight requires a readable local regular file. Open it
    // through the File overload, which discovers sibling indexes by name.
    let mut reader = crate::helpers::hts_pipeline2::factory()
        .setValidationStringency(validation)
        .open(input.to_string_lossy())
        .map_err(|e| crate::helpers::hts_records::factory_error(clp.ch, e))?;
    let header = reader
        .getFileHeader()
        .ok_or_else(|| Fault::Internal("reader without a header".into()))?;
    let sort = header.getSortOrder();
    if sort != SortOrder::coordinate {
        if !assume_sorted {
            let absolute = runtime::file_absolute_path(clp.ch, &input)?.to_string_lossy();
            let msg = format!(
                "File {absolute} should be coordinate sorted but the header says the sort order is {sort}. If you believe the file to be coordinate sorted you may pass ASSUME_SORTED=true"
            );
            return Err(picard_exception(clp.ch, &JavaString::of(&msg)));
        }
        let msg =
            format!("File reports sort order '{sort}', assuming it's coordinate sorted anyway.");
        runtime::log(clp.ch, CLASS, Level::Warning, None, &[Value::str(&msg)])?;
    }
    let output = output_file(clp)?;
    let mut collector = C::setup(clp, &output)?;
    let path = if let Some(chart) = C::CHART {
        let path = chart_path(clp, chart.class)?;
        if let Some(p) = &path {
            bytes::assert_file_is_writable(clp.ch, p)?;
        }
        path
    } else {
        None
    };
    let subtitle = match header.getReadGroups() {
        [group] => group.getLibrary().unwrap_or_default().to_owned(),
        _ => String::new(),
    };
    let mut progress = Progress::new(clp.ch)?;
    let records = reader
        .iterator()
        .map_err(|e| crate::helpers::hts_records::read_error(clp.ch, e))?;
    for result in records {
        let rec = result.map_err(|e| crate::helpers::hts_records::read_error(clp.ch, e))?;
        collector.accept(&rec).map_err(|e| e.raise(clp.ch))?;
        progress.record(clp.ch, &rec)?;
        if stop > 0 && progress.count >= stop {
            break;
        }
    }
    // CloserUtil.close discards IOExceptions.
    let _ = reader.close();
    let has_data = collector.has_plot_data();
    collector.finish(clp, &output)?;
    if let Some(chart) = C::CHART {
        if !has_data && (path.is_some() || chart.warn_without_chart) {
            runtime::log(
                clp.ch,
                chart.class,
                Level::Warning,
                None,
                &[Value::str(
                    "No valid bases found in input file. No plot will be produced.",
                )],
            )?;
        } else if let Some(path) = path {
            chart.draw(clp.ch, &input, &output, &path, &subtitle)?;
        }
    }
    Ok(0)
}

// AbstractProgressLogger.record. Keep its two clock origins separate and
// let the JVM format the grouped counts, times and last position.
#[derive(Default)]
struct Progress {
    start: i64,
    period: i64,
    count: i64,
    chrom: String,
    pos: i32,
    decreases: i64,
}

impl Progress {
    fn new<T: Transport>(ch: &mut Channel<T>) -> Result<Self, Fault> {
        Ok(Self {
            start: runtime::now(ch)?.0,
            ..Self::default()
        })
    }

    fn record<T: Transport>(&mut self, ch: &mut Channel<T>, rec: &SAMRecord) -> Result<(), Fault> {
        let chrom = rec.getReferenceName();
        let pos = rec.getAlignmentStart();
        if self.chrom != chrom {
            self.chrom.clear();
            self.chrom.push_str(chrom);
        } else if chrom != "*" && pos < self.pos {
            self.decreases = self.decreases.wrapping_add(1);
        }
        self.pos = pos;
        if self.count == 0 {
            self.period = runtime::now(ch)?.0;
        }
        self.count = self.count.wrapping_add(1);
        if self.count % 1_000_000 != 0 {
            return Ok(());
        }
        let now = runtime::now(ch)?.0;
        let elapsed = now.wrapping_sub(self.start) / 1000;
        let period = now.wrapping_sub(self.period) / 1000;
        self.period = now;
        let location = if chrom == "*" {
            Value::str("*/*")
        } else {
            Value::Str(runtime::format(
                ch,
                "%s:%,d",
                &[Value::str(chrom), Value::Int(pos)],
            )?)
        };
        let mut msg = runtime::format(
            ch,
            "Processed %,13d records.  Elapsed time: %02d:%02d:%02ds.  Time for last %,d: %,4ds.  Last read position: %s",
            &[
                Value::Long(self.count),
                Value::Long(elapsed / 3600),
                Value::Long(elapsed / 60 % 60),
                Value::Long(elapsed % 60),
                Value::Int(1_000_000),
                Value::Long(period),
                location,
            ],
        )?;
        if self.decreases > 1000
            && let Some(name) = rec.getReadName()
        {
            msg.0.extend(".  Last read name: ".encode_utf16());
            msg.0.extend(name.encode_utf16());
        }
        runtime::log(ch, CLASS, Level::Info, None, &[Value::Str(msg)])?;
        ch.flush()
    }
}

/// MetricsFile.write(File) for the numeric beans and histograms used here.
/// Header strings are captured by the template, including Barclay's defaults
/// and the actual start date. FileWriter uses UTF-8 in the admitted locale.
pub(super) struct Metrics<'a, T: Transport> {
    ch: &'a mut Channel<T>,
    out: BufWriter<File>,
    pattern: String,
    args: Vec<Value>,
    decimals: BTreeMap<u64, JavaString>,
}

fn write_error(error: std::io::Error) -> Fault {
    // There is no service to replay a write failure on this open descriptor.
    Fault::Internal(format!("writing open metrics file: {error}"))
}

impl<'a, T: Transport> Metrics<'a, T> {
    pub(super) fn open(clp: &'a mut Clp<'_, T>, path: &JavaString) -> Result<Self, Fault> {
        let file = match File::create(path.to_string_lossy()) {
            Ok(file) => file,
            Err(err) => {
                // Only a failed open goes to FileWriter for the JVM's cause.
                match bytes::write_text(clp.ch, bytes::Write::FileWriter, path, &[]) {
                    Err(Fault::Thrown(ioe))
                        if runtime::token_instanceof(clp.ch, ioe.id, "java.io.IOException")? =>
                    {
                        let mut msg = JavaString::of("Could not write metrics to file: ");
                        msg.0.extend(runtime::file_absolute_path(clp.ch, path)?.0);
                        return Err(throwable(
                            clp.ch,
                            "htsjdk.samtools.SAMException",
                            Some(&msg),
                            Some(&ioe),
                        ));
                    }
                    Err(other) => return Err(other),
                    Ok(()) => {
                        return Err(Fault::Internal(format!("metrics open changed after {err}")));
                    }
                }
            }
        };
        let mut out = BufWriter::new(file);
        for header in clp.default_headers() {
            writeln!(
                out,
                "## htsjdk.samtools.metrics.StringHeader\n# {}",
                header.to_string_lossy()
            )
            .map_err(write_error)?;
        }
        writeln!(out).map_err(write_error)?;
        Ok(Self {
            ch: clp.ch,
            out,
            pattern: String::new(),
            args: vec![],
            decimals: BTreeMap::new(),
        })
    }

    pub(super) fn bean(&mut self, class: &str, columns: &str) -> Result<(), Fault> {
        writeln!(self.out, "## METRICS CLASS\t{class}\n{columns}").map_err(write_error)
    }

    pub(super) fn finish_bean(mut self) -> Result<(), Fault> {
        self.flush_rows()?;
        self.out.write_all(b"\n\n").map_err(write_error)?;
        self.out.flush().map_err(write_error)
    }

    // Distinct doubles in this FORMAT chunk go to the JVM together.
    // Keep first-use order and retain the formatted values across flushes.
    fn format_decimals(&mut self) -> Result<(), Fault> {
        let mut pending = Vec::new();
        for value in &self.args {
            if let Value::Double(bits) = value
                && let std::collections::btree_map::Entry::Vacant(entry) =
                    self.decimals.entry(*bits)
            {
                entry.insert(JavaString::default());
                pending.push(*bits);
            }
        }
        if !pending.is_empty() {
            // Same HALF_DOWN tie adjustment as the scalar requests. At an
            // exactly representable six-place tie, 128*x is an odd integer.
            let numbers: Vec<_> = pending
                .iter()
                .map(|&bits| {
                    let x = f64::from_bits(bits);
                    if (x * 128.0) % 2.0 == 1.0 {
                        x.next_down()
                    } else {
                        x
                    }
                })
                .collect();
            let texts = runtime::decimal_batch(self.ch, "0.######", &numbers)?;
            self.decimals.extend(pending.into_iter().zip(texts));
        }
        for value in &mut self.args {
            if let Value::Double(bits) = value {
                *value = Value::Str(self.decimals[bits].clone());
            }
        }
        Ok(())
    }

    pub(super) fn row(&mut self, values: impl IntoIterator<Item = Value>) -> Result<(), Fault> {
        for (i, value) in values.into_iter().enumerate() {
            if i != 0 {
                self.pattern.push('\t');
            }
            self.pattern.push_str(if matches!(value, Value::Double(_)) {
                "%s"
            } else {
                "%d"
            });
            self.args.push(value);
        }
        self.pattern.push('\n');
        if self.args.len() >= 512 {
            self.flush_rows()?;
        }
        Ok(())
    }

    fn flush_rows(&mut self) -> Result<(), Fault> {
        if !self.args.is_empty() {
            self.format_decimals()?;
            let text = runtime::format(self.ch, &self.pattern, &self.args)?;
            self.out
                .write_all(text.to_string_lossy().as_bytes())
                .map_err(write_error)?;
            self.pattern.clear();
            self.args.clear();
        }
        Ok(())
    }

    /// MetricsFile skips empty columns and visits the union of sorted
    /// keys. Missing bins in a retained column print as zero.
    pub(super) fn histograms(
        mut self,
        class: &str,
        key: &str,
        columns: &[(&str, BTreeMap<i32, f64>)],
    ) -> Result<(), Fault> {
        writeln!(self.out).map_err(write_error)?;
        let columns: Vec<_> = columns
            .iter()
            .filter(|(_, bins)| !bins.is_empty())
            .collect();
        if !columns.is_empty() {
            write!(self.out, "## HISTOGRAM\t{class}\n{key}").map_err(write_error)?;
            let mut keys = BTreeSet::new();
            for (label, bins) in &columns {
                write!(self.out, "\t{label}").map_err(write_error)?;
                keys.extend(bins.keys().copied());
            }
            writeln!(self.out).map_err(write_error)?;
            for k in keys {
                let values = columns
                    .iter()
                    .map(|(_, bins)| Value::double(*bins.get(&k).unwrap_or(&0.0)));
                self.row(std::iter::once(Value::Int(k)).chain(values))?;
            }
            self.flush_rows()?;
        }
        writeln!(self.out).map_err(write_error)?;
        self.out.flush().map_err(write_error)
    }
}

use crate::helpers::hts_records::AlignmentIo;
use crate::picard::cmdline::{
    argumentcollections::required_output_argument_collection::RequiredOutputArgumentCollection,
    command_line_program::NativeResult,
};
use crate::picard::util::sequence_dictionary_utils::SequenceDictionaryUtils;
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader,
    reference::{ReferenceSequence, ReferenceSequenceFileWalker},
    util::IOUtil,
};

/// Each collector receives the same alignment and reference before any early stop.
#[allow(non_snake_case)]
pub trait SinglePassCollector {
    fn usesNoRefReads(&self) -> bool {
        true
    }
    fn setup(&mut self, header: &SAMFileHeader, input: &str) -> NativeResult<()>;
    fn acceptRead(
        &mut self,
        record: &SAMRecord,
        reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()>;
    fn finish(&mut self) -> NativeResult<()>;
}

pub struct SinglePassSamProgram<'a> {
    pub input: &'a str,
    pub io: AlignmentIo,
    pub assume_sorted: bool,
    pub stop_after: i64,
}
#[allow(non_snake_case)]
impl SinglePassSamProgram<'_> {
    pub fn getOutputArgumentCollection<'a>() -> RequiredOutputArgumentCollection<'a> {
        RequiredOutputArgumentCollection::new()
    }
    pub fn setReferenceSequence(&mut self, path: Option<&str>) {
        self.io.reference = path.map(Into::into);
    }
    pub fn doWork(&self, collector: &mut dyn SinglePassCollector) -> NativeResult<()> {
        self.makeItSo(&mut [collector])
    }
    pub fn makeItSo(&self, collectors: &mut [&mut dyn SinglePassCollector]) -> NativeResult<()> {
        IOUtil::assertFileIsReadable(self.input)?;
        let mut reader = self.io.reader(self.input)?;
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let mut walker = if let Some(path) = self.io.reference.as_deref() {
            IOUtil::assertFileIsReadable(path)?;
            let ref_reader = ReferenceSequenceFileWalker::fromPath(path)?;
            let dict = header.getSequenceDictionary();
            if !dict.isEmpty() {
                SequenceDictionaryUtils::assertSequenceDictionariesEqual(
                    Some(dict),
                    self.input,
                    ref_reader.getSequenceDictionary(),
                    &path.to_string_lossy(),
                )?;
            }
            Some(ref_reader)
        } else {
            None
        };
        let order = header.getSortOrder();
        if order != SortOrder::coordinate && !self.assume_sorted {
            return Err(format!("File {} should be coordinate sorted but the header says the sort order is {order:?}. If you believe the file to be coordinate sorted you may pass ASSUME_SORTED=true",self.input).into());
        }
        let mut all_records = false;
        for collector in collectors.iter_mut() {
            collector.setup(&header, self.input)?;
            all_records |= collector.usesNoRefReads();
        }
        for (index, item) in reader.iterator()?.enumerate() {
            let record = item?;
            let reference = if let Some(w) = walker.as_mut() {
                let i = record.getReferenceIndex()?;
                if i == SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX {
                    None
                } else {
                    Some(w.get(i)?)
                }
            } else {
                None
            };
            for collector in collectors.iter_mut() {
                collector.acceptRead(&record, reference)?;
            }
            if self.stop_after > 0 && (index as i64) + 1 >= self.stop_after {
                break;
            }
            if !all_records
                && record.getReferenceIndex()? == SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX
            {
                break;
            }
        }
        drop(reader);
        for collector in collectors {
            collector.finish()?;
        }
        Ok(())
    }
}
