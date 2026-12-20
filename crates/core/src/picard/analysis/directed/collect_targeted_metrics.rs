//! Port of `picard/analysis/directed/CollectTargetedMetrics.java` (owner: T18).

//! Standalone ALL_READS path. Preflight has checked readability of all
//! inputs, ruled out CRAM, and excluded aliases involving any output.
use ruhtsjdk::htsjdk::samtools::{
    SAMSequenceDictionary, SamReader,
    reference::ReferenceSequenceFileFactory,
    util::{IntervalList, SequenceUtil},
};
use rupicard_boundary::batch::{self, Caps};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{
    bytes,
    runtime::{self, Level},
};

use super::target_metrics::Metrics;
use super::target_metrics_collector::Collector;
use crate::helpers::hts_records::{common, exception, field, file, pipeline_reader, read_error};
use crate::picard::analysis::{single_pass_sam_program::boolean, theoretical_sensitivity};
use crate::picard::cmdline::command_line_program::Clp;
use crate::picard::picard_exception::picard_exception_from;

const CLASS: &str = "picard.analysis.directed.CollectTargetedMetrics";

pub(super) trait Panel {
    const COMMAND: &'static str;
    const INTERVALS: &'static str;
    const PROBE_LIST: bool;
    const NAME: &'static str;
    const BEAN: &'static str;
    const COLUMNS: &'static str;
    fn convert<T: Transport>(
        ch: &mut Channel<T>,
        caps: &Caps,
        metrics: &Metrics,
    ) -> Result<Vec<Value>, Fault>;
}

pub(super) struct Settings {
    pub near: i32,
    pub mapq: i32,
    pub baseq: i32,
    pub clip: bool,
    pub indels: bool,
    pub cap: usize,
    pub sample_size: usize,
    pub per_target: Option<JavaString>,
    pub per_base: Option<JavaString>,
    pub caps: Caps,
}

fn optional<T: Transport>(clp: &mut Clp<'_, T>, key: &str) -> Result<Option<JavaString>, Fault> {
    match field(clp, CLASS, key)? {
        Value::File(path) => Ok(Some(path)),
        Value::Null => Ok(None),
        _ => Err(Fault::Internal(format!("expected optional File in {key}"))),
    }
}

pub(super) fn validate<T: Transport>(
    clp: &mut Clp<'_, T>,
) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
    // The routing table admits only ALL_READS.
    if clp.reference_sequence.is_none() && optional(clp, "PER_TARGET_COVERAGE")?.is_some() {
        return Ok(Some(vec![Some(JavaString::of(
            "Must supply REFERENCE_SEQUENCE when supplying PER_TARGET_COVERAGE",
        ))]));
    }
    Ok(None)
}

fn integer<T: Transport>(clp: &mut Clp<'_, T>, key: &str) -> Result<i32, Fault> {
    match field(clp, CLASS, key)? {
        Value::Int(i) => Ok(i),
        _ => Err(Fault::Internal(format!("expected int in {key}"))),
    }
}

fn list_files<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
    key: &str,
) -> Result<Vec<JavaString>, Fault> {
    let Value::List(items) = field(clp, class, key)? else {
        return Err(Fault::Internal(format!("expected paths for {key}")));
    };
    items
        .into_iter()
        .map(|item| match item {
            Value::File(path) => Ok(path),
            _ => Err(Fault::Internal(format!("expected a file for {key}"))),
        })
        .collect()
}

fn intervals<T: Transport>(
    ch: &mut Channel<T>,
    paths: &[JavaString],
    from_files: bool,
) -> Result<IntervalList, Fault> {
    if !from_files {
        return read_intervals(ch, &paths[0]);
    }
    // IntervalList.fromFiles reads every file before comparing the
    // dictionaries in addOther. Preserve the typed SequenceUtil failure.
    let lists = paths
        .iter()
        .map(|path| read_intervals(ch, path))
        .collect::<Result<Vec<_>, _>>()?;
    for item in lists.iter().skip(1) {
        SequenceUtil::assertSequenceDictionariesEqual(
            lists[0].getHeader().getSequenceDictionary(),
            item.getHeader().getSequenceDictionary(),
        )
        .map_err(|e| exception(ch, e.className(), Some(e.getMessage())))?;
    }
    IntervalList::concatenateAll(&lists).map_err(Fault::Internal)
}

/// Use the component codecs of IntervalList.fromFiles. Its convenience
/// reader writes unknown-contig warnings directly to stderr and erases
/// the exception type. Picard logs the warnings at the current verbosity.
fn read_intervals<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
) -> Result<IntervalList, Fault> {
    use ruhtsjdk::htsjdk::samtools::{SAMTextHeaderCodec, util::BufferedLineReader};
    use ruhtsjdk::htsjdk::tribble::{IntervalList::IntervalListCodec, TribbleException};
    let io_error = |e| Fault::Internal(format!("reading interval list: {e}"));
    let file = std::fs::File::open(path.to_string_lossy()).map_err(io_error)?;
    let mut input = BufferedLineReader::new(file);
    if input.peek().map_err(io_error)? != i32::from(b'@') {
        return Err(exception(
            ch,
            "java.lang.IllegalStateException",
            Some("Interval list file must contain header. ".into()),
        ));
    }
    let mut warnings = Vec::new();
    let header =
        SAMTextHeaderCodec::new().decodeWithWarnings(&mut input, Some("BufferedReader"), |s| {
            warnings.push(s.to_owned())
        });
    for msg in warnings {
        runtime::log(
            ch,
            "htsjdk.samtools.SAMTextHeaderCodec",
            Level::Warning,
            None,
            &[Value::str(&msg)],
        )?;
    }
    let header = header.map_err(|e| exception(ch, e.className(), Some(e.getMessage())))?;
    let codec = IntervalListCodec::withDictionary(header.getSequenceDictionary().clone());
    let mut list = IntervalList::new(header);
    while let Some(line) = input.readLine().map_err(io_error)? {
        let mut warning = None;
        let parsed = codec.decodeWithWarnings(&line, |s| warning = Some(s.to_owned()));
        if let Some(msg) = warning {
            runtime::log(
                ch,
                "htsjdk.tribble.IntervalList.IntervalListCodec",
                Level::Warning,
                None,
                &[Value::str(&msg)],
            )?;
        }
        match parsed {
            Ok(None) => (),
            Ok(Some(interval)) => list.add(interval).map_err(Fault::Internal)?,
            Err(e) => {
                if let Some(err) = e
                    .get_ref()
                    .and_then(|e| e.downcast_ref::<TribbleException>())
                {
                    return Err(exception(ch, err.getClassName(), err.getMessageOption()));
                }
                let text = e.to_string();
                if text.starts_with("Invalid strand field: ")
                    || text.starts_with("Coordinate less than 1: ")
                    || text.starts_with("Start value of ")
                    || text.starts_with("interval with end: ")
                {
                    return Err(exception(
                        ch,
                        "java.lang.IllegalArgumentException",
                        Some(text),
                    ));
                }
                if e.kind() == std::io::ErrorKind::InvalidInput {
                    // FormatUtil.parseInt on the two coordinates. Have
                    // the JVM construct the NumberFormatException itself.
                    for token in line.split('\t').skip(1).take(2) {
                        runtime::parse_number(
                            ch,
                            runtime::Number::Integer,
                            &JavaString::of(token),
                        )?;
                    }
                }
                return Err(io_error(e));
            }
        }
    }
    Ok(list)
}

fn check_dictionary<T: Transport>(
    ch: &mut Channel<T>,
    reads: &SAMSequenceDictionary,
    input: &JavaString,
    other: Option<&SAMSequenceDictionary>,
    name: &str,
) -> Result<(), Fault> {
    if let Err(e) = SequenceUtil::assertSequenceDictionariesEqual(reads, other) {
        let failure = exception(ch, e.className(), Some(e.getMessage()));
        if let Fault::Thrown(token) = &failure
            && runtime::token_instanceof(
                ch,
                token.id,
                "htsjdk.samtools.util.SequenceUtil$SequenceListsDifferException",
            )?
        {
            let msg = JavaString::of(&format!(
                "Sequence dictionary for ({input}) does not match sequence dictionary for ({name})"
            ));
            return Err(picard_exception_from(ch, &msg, token));
        }
        return Err(failure);
    }
    Ok(())
}

pub(super) fn run<P: Panel, T: Transport>(clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
    let target_files = list_files(clp, CLASS, "TARGET_INTERVALS")?;
    let input = file(clp, CLASS, "INPUT")?;
    let output = JavaString::of(&file(clp, CLASS, "OUTPUT")?);
    bytes::assert_file_is_writable(clp.ch, &output)?;
    let per_target = optional(clp, "PER_TARGET_COVERAGE")?;
    if let Some(path) = &per_target {
        bytes::assert_file_is_writable(clp.ch, path)?;
    }
    let policy = common(clp)?.validation_stringency;
    let mut reader = pipeline_reader(clp.ch, &input, &policy)?;
    let targets = intervals(clp.ch, &target_files, true)?;
    let dict = reader
        .getFileHeader()
        .ok_or_else(|| Fault::Internal("missing header".into()))?
        .getSequenceDictionary();
    let absolute = runtime::file_absolute_path(clp.ch, &JavaString::of(&input))?;
    check_dictionary(
        clp.ch,
        dict,
        &absolute,
        Some(targets.getHeader().getSequenceDictionary()),
        "target intervals",
    )?;
    let probe_files = if P::PROBE_LIST {
        list_files(clp, P::COMMAND, P::INTERVALS)?
    } else {
        vec![JavaString::of(&file(clp, P::COMMAND, P::INTERVALS)?)]
    };
    let checked_probes = intervals(clp.ch, &probe_files, P::PROBE_LIST)?;
    check_dictionary(
        clp.ch,
        dict,
        &absolute,
        Some(checked_probes.getHeader().getSequenceDictionary()),
        "probe intervals",
    )?;

    drop(checked_probes);
    let reference = if let Some(path) = &clp.reference_sequence {
        let fasta = ReferenceSequenceFileFactory::getReferenceSequenceFile(path.to_string_lossy())
            .map_err(|e| exception(clp.ch, e.getClassName(), e.getMessage().map(str::to_owned)))?;
        let name = runtime::file_absolute_path(clp.ch, path)?;
        check_dictionary(
            clp.ch,
            dict,
            &absolute,
            fasta.getSequenceDictionary(),
            &name.to_string_lossy(),
        )?;
        Some(fasta)
    } else {
        None
    };

    // Picard loads the probe list again when constructing the collector.
    let probes = intervals(clp.ch, &probe_files, P::PROBE_LIST)?;
    let name = match field(clp, P::COMMAND, P::NAME)? {
        Value::Str(s) => s,
        Value::Null => {
            let mut names = Vec::new();
            for path in &probe_files {
                let base = bytes::file_name(clp.ch, path)?.to_string_lossy();
                names.push(JavaString::of(
                    base.split_once('.').map_or(&base, |(s, _)| s),
                ));
            }
            if P::PROBE_LIST {
                names = rupicard_spi::functions::sorted_strings(clp.ch, &names)?;
            }
            JavaString::of(
                &names
                    .iter()
                    .map(JavaString::to_string_lossy)
                    .collect::<Vec<_>>()
                    .join("."),
            )
        }
        _ => return Err(Fault::Internal("expected probe set name".into())),
    };
    let requested = std::env::var_os(batch::ENV);
    let requested = batch::requested(requested.as_deref().as_slice()).map_err(Fault::Internal)?;
    let caps = batch::caps(requested, runtime::memory(clp.ch)?.max as u64);
    let settings = Settings {
        near: integer(clp, "NEAR_DISTANCE")?,
        mapq: integer(clp, "MINIMUM_MAPPING_QUALITY")?,
        baseq: integer(clp, "MINIMUM_BASE_QUALITY")?,
        clip: boolean(clp, CLASS, "CLIP_OVERLAPPING_READS")?,
        indels: boolean(clp, CLASS, "INCLUDE_INDELS")?,
        cap: integer(clp, "COVERAGE_CAP")? as usize,
        sample_size: integer(clp, "SAMPLE_SIZE")? as usize,
        per_target,
        per_base: optional(clp, "PER_BASE_COVERAGE")?,
        caps,
    };
    let samples = settings.sample_size;
    let mut collector = Collector::new(clp.ch, settings, name, &targets, &probes, reference)?;
    let mut progress = Progress::new(clp.ch)?;
    for item in reader.iterator().map_err(|e| read_error(clp.ch, e))? {
        let mut rec = item.map_err(|e| read_error(clp.ch, e))?;
        collector.accept(clp.ch, &mut rec)?;
        progress.record(clp.ch, &rec, P::COMMAND)?;
    }
    collector.finish(clp.ch)?;
    let values = P::convert(clp.ch, &caps, &collector.metrics)?;
    collector.metrics.write::<P, _>(clp, &output, values)?;
    if let Some(path) = optional(clp, "THEORETICAL_SENSITIVITY_OUTPUT")? {
        let Value::List(items) = field(clp, CLASS, "ALLELE_FRACTION")? else {
            return Err(Fault::Internal("expected allele fractions".into()));
        };
        let fractions = items
            .into_iter()
            .map(|item| match item {
                Value::Double(bits) => Ok(f64::from_bits(bits)),
                _ => Err(Fault::Internal("expected double allele fraction".into())),
            })
            .collect::<Result<Vec<_>, _>>()?;
        let msg = runtime::format(
            clp.ch,
            "Calculating theoretical sentitivity at %d allele fractions.",
            &[Value::Int(fractions.len() as i32)],
        )?;
        runtime::log(clp.ch, P::COMMAND, Level::Info, None, &[Value::Str(msg)])?;
        let results = theoretical_sensitivity::calculate_sensitivities(
            clp.ch,
            &caps,
            &collector.metrics.depths,
            &collector.metrics.qualities,
            samples,
            &fractions,
        )?;
        Metrics::write_sensitivity(clp, &path, samples, &fractions, results)?;
    }
    let _ = reader.close();
    Ok(0)
}

// Adapted from the private SinglePassSamProgram logger with the concrete
// command as the log owner. AbstractProgressLogger.record. Keep its two clock origins separate and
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

    fn record<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        rec: &ruhtsjdk::htsjdk::samtools::SAMRecord,
        class: &str,
    ) -> Result<(), Fault> {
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
        runtime::log(ch, class, Level::Info, None, &[Value::Str(msg)])?;
        ch.flush()
    }
}
