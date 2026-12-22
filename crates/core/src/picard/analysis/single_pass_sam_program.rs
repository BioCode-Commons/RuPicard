//! Port of `picard/analysis/SinglePassSamProgram.java` (owner: U-COLLECT).
//!
//! Native collectors share one pass over an alignment stream. Legacy collectors below still use the original transport.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufWriter, Write};

use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMRecordError, SamReader, SortOrder};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::arguments::{self, Target};
use rupicard_spi::bytes;
use rupicard_spi::runtime;

use crate::picard::cmdline::command_line_program::{Clp, check_r_installation};
use crate::picard::picard_exception::throwable;
use crate::picard::util::r_executor::{self, Process};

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

use crate::picard::util::r_executor::RExecutor;
use ruhtsjdk::htsjdk::samtools::metrics::MetricsFile;
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JavaException};
use std::path::Path;

/// Shared options for the three cycle collectors, including the original chart contract.
pub struct CycleOutput<'a> {
    pub input: &'a str,
    pub output: &'a str,
    pub chart: Option<&'a str>,
    pub aligned_only: bool,
    pub pf_only: bool,
    pub headers: MetricsFile<i32>,
}
impl CycleOutput<'_> {
    pub(super) fn validate(&self) -> NativeResult<Option<Vec<String>>> {
        if self.chart.is_none() {
            return Ok(None);
        }
        let executor = RExecutor::default();
        if executor
            .runningInGatkLiteDocker()
            .map_err(|e| e.as_exception())?
        {
            return Ok(Some(vec!["The histogram file cannot be written because it requires R, which is not available in the GATK Lite Docker image.".into()]));
        }
        if let Err(e) = executor.executeFromClasspath(
            Some(&JStr::from("picard/analysis/checkRInstallation.R")),
            Some(&[]),
        ) {
            if e.class() == "htsjdk.samtools.SAMException" {
                return Ok(Some(vec![
                    "R is not installed on this machine. It is required for creating the chart."
                        .into(),
                ]));
            }
            return Err(e.as_exception().into());
        }
        Ok(None)
    }
    pub(super) fn subtitle(&self, header: &SAMFileHeader) -> NativeResult<String> {
        if let Some(chart) = self.chart {
            IOUtil::assertFileIsWritable(chart)?;
        }
        Ok(match header.getReadGroups() {
            [group] => group.getLibrary().unwrap_or_default().to_owned(),
            _ => String::new(),
        })
    }
    pub(super) fn skip(&self, rec: &SAMRecord) -> bool {
        (self.pf_only && rec.getReadFailsVendorQualityCheckFlag())
            || (self.aligned_only && rec.getReadUnmappedFlag())
            || rec.isSecondaryOrSupplementary()
    }
    pub(super) fn plot(
        &self,
        subtitle: &str,
        script: &str,
        failure_name: &str,
    ) -> NativeResult<()> {
        let Some(chart) = self.chart else {
            return Ok(());
        };
        let output = std::path::absolute(self.output)?;
        let chart = std::path::absolute(chart)?;
        let name = Path::new(self.input).file_name().unwrap_or_default();
        let args = [
            Some(JStr::from(output.to_string_lossy().as_ref())),
            Some(JStr::from(chart.to_string_lossy().replace('%', "%%"))),
            Some(JStr::from(name.to_string_lossy().as_ref())),
            Some(JStr::from(subtitle)),
        ];
        let status = RExecutor::default()
            .executeFromClasspath(
                Some(&JStr::from(format!("picard/analysis/{script}"))),
                Some(&args),
            )
            .map_err(|e| e.as_exception())?;
        if status != 0 {
            return Err(JavaException {
                class: "picard.PicardException",
                message: Some(
                    format!("R script {failure_name} failed with return code {status}").into(),
                ),
            }
            .into());
        }
        Ok(())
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
            let input = std::path::absolute(self.input)?;
            return Err(JavaException{
                class:"picard.PicardException",
                message:Some(format!("File {} should be coordinate sorted but the header says the sort order is {order:?}. If you believe the file to be coordinate sorted you may pass ASSUME_SORTED=true",input.display()).into())
            }.into());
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
