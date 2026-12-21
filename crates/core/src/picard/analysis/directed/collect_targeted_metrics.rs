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

use self::pending_target::Metrics;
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

// Keep the existing command writer local to the pending collector migration.
pub(super) mod pending_target {
    //! Numeric bean and text sinks. Keep the coverage PrintWriters separate
    //! from MetricsFile: only the former suppress errors after opening.
    use std::collections::BTreeMap;
    use std::fs::File;
    use std::io::{BufWriter, Write};

    use rupicard_boundary::channel::{Channel, Fault, Transport};
    use rupicard_boundary::value::Value;
    use rupicard_boundary::wire::JavaString;
    use rupicard_spi::{bytes, runtime};

    use super::Panel;
    use crate::picard::analysis::theoretical_sensitivity::LOG_ODDS;
    use crate::picard::cmdline::command_line_program::Clp;
    use crate::picard::picard_exception::{throwable, throwable_from};

    pub(in super::super) const THRESHOLDS: [i32; 17] = [
        1, 2, 10, 20, 30, 40, 50, 100, 250, 500, 1000, 2500, 5000, 10000, 25000, 50000, 100000,
    ];
    const COMMON: &str = concat!(
        "TARGET_TERRITORY\tGENOME_SIZE\tTOTAL_READS\tPF_READS\tPF_BASES\tPF_UNIQUE_READS\t",
        "PF_UQ_READS_ALIGNED\tPF_BASES_ALIGNED\tPF_UQ_BASES_ALIGNED\tON_TARGET_BASES\t",
        "PCT_PF_READS\tPCT_PF_UQ_READS\tPCT_PF_UQ_READS_ALIGNED\tMEAN_TARGET_COVERAGE\t",
        "MEDIAN_TARGET_COVERAGE\tMAX_TARGET_COVERAGE\tMIN_TARGET_COVERAGE\tZERO_CVG_TARGETS_PCT\t",
        "PCT_EXC_DUPE\tPCT_EXC_ADAPTER\tPCT_EXC_MAPQ\tPCT_EXC_BASEQ\tPCT_EXC_OVERLAP\t",
        "PCT_EXC_OFF_TARGET\tFOLD_80_BASE_PENALTY"
    );

    #[derive(Default)]
    pub(in super::super) struct Metrics {
        pub name: JavaString,
        pub probe_size: i64,
        pub target_size: i64,
        pub genome: i64,
        pub reads: i64,
        pub pf: i64,
        pub bases: i64,
        pub unique: i64,
        pub unique_mapped: i64,
        pub aligned: i64,
        pub unique_aligned: i64,
        pub pairs: i64,
        pub unique_pairs: i64,
        pub on: i64,
        pub near: i64,
        pub off: i64,
        pub on_target: i64,
        pub paired_bases: i64,
        pub duplicates: i64,
        pub adapters: i64,
        pub low_mapq: i64,
        pub overlap: f64,
        pub low_baseq: f64,
        pub off_target: f64,
        pub high: Vec<i64>,
        pub depths: Vec<i64>,
        pub qualities: Vec<i64>,
        pub uncapped: Vec<i64>,
        pub mean: f64,
        pub median: f64,
        pub max: i32,
        pub min: i32,
        pub zero: f64,
        pub fold80: f64,
        pub fractions: [f64; THRESHOLDS.len()],
        pub at_dropout: f64,
        pub gc_dropout: f64,
        pub het: f64,
        pub het_q: i32,
    }

    impl Metrics {
        pub fn denominator(&self) -> f64 {
            (self.on + self.near + self.off) as f64
        }

        pub fn write<P: Panel, T: Transport>(
            &self,
            clp: &mut Clp<'_, T>,
            output: &JavaString,
            mut row: Vec<Value>,
        ) -> Result<(), Fault> {
            let mut columns = format!("{}\t{COMMON}", P::COLUMNS);
            for depth in THRESHOLDS {
                columns.push_str(&format!("\tPCT_TARGET_BASES_{depth}X"));
            }
            columns.push_str(
                "\tAT_DROPOUT\tGC_DROPOUT\tHET_SNP_SENSITIVITY\tHET_SNP_Q\tSAMPLE\tLIBRARY\tREAD_GROUP",
            );
            let mut t = Table::metrics(clp, output, P::BEAN, &columns)?;
            let aligned = self.aligned as f64;
            row.extend(
                [
                    self.target_size,
                    self.genome,
                    self.reads,
                    self.pf,
                    self.bases,
                    self.unique,
                    self.unique_mapped,
                    self.aligned,
                    self.unique_aligned,
                    self.on_target,
                ]
                .map(Value::Long),
            );
            row.extend(
                [
                    self.pf as f64 / self.reads as f64,
                    self.unique as f64 / self.reads as f64,
                    self.unique_mapped as f64 / self.unique as f64,
                    self.mean,
                    self.median,
                ]
                .map(Value::double),
            );
            row.extend([Value::Int(self.max), Value::Int(self.min)]);
            row.extend(
                [
                    self.zero,
                    self.duplicates as f64 / aligned,
                    self.adapters as f64 / aligned,
                    self.low_mapq as f64 / aligned,
                    self.low_baseq / aligned,
                    self.overlap / aligned,
                    self.off_target / aligned,
                    self.fold80,
                ]
                .map(Value::double),
            );
            row.extend(self.fractions.map(Value::double));
            row.extend([
                Value::double(self.at_dropout),
                Value::double(self.gc_dropout),
                Value::double(self.het),
                Value::Int(self.het_q),
                Value::Null,
                Value::Null,
                Value::Null,
            ]);
            if row.len() != columns.split('\t').count() {
                return Err(Fault::Internal("target bean width".into()));
            }
            t.row(row)?;
            t.line("\n## HISTOGRAM\tjava.lang.Integer\ncoverage_or_base_quality\thigh_quality_coverage_count\tunfiltered_baseq_count")?;
            for bin in 0..self.high.len().max(self.uncapped.len()) {
                t.row([
                    Value::Int(bin as i32),
                    Value::Long(*self.high.get(bin).unwrap_or(&0)),
                    Value::Long(*self.uncapped.get(bin).unwrap_or(&0)),
                ])?;
            }
            t.line("")?;
            t.finish()
        }

        pub fn write_sensitivity<T: Transport>(
            clp: &mut Clp<'_, T>,
            path: &JavaString,
            samples: usize,
            fractions: &[f64],
            results: Vec<(f64, i32)>,
        ) -> Result<(), Fault> {
            let mut t = Table::metrics(
                clp,
                path,
                "picard.analysis.TheoreticalSensitivityMetrics",
                "ALLELE_FRACTION\tTHEORETICAL_SENSITIVITY\tTHEORETICAL_SENSITIVITY_Q\tLOG_ODDS_THRESHOLD\tSAMPLE_SIZE",
            )?;
            for (&f, (s, q)) in fractions.iter().zip(results) {
                t.row([
                    Value::double(f),
                    Value::double(s),
                    Value::Int(q),
                    Value::double(LOG_ODDS),
                    Value::Int(samples as i32),
                ])?;
            }
            t.line("\n")?;
            t.finish()
        }
    }

    #[derive(Clone, Copy, PartialEq)]
    pub(in super::super) enum Output {
        Metrics,
        Target,
        Base,
    }

    fn failed_open<T: Transport>(
        ch: &mut Channel<T>,
        path: &JavaString,
        kind: Output,
    ) -> Result<File, Fault> {
        // Same underlying opens as MetricsFile/FileWriter, PrintWriter(File)
        // and IOUtil's uncompressed Files.newOutputStream respectively.
        let how = if kind == Output::Base {
            bytes::Write::BufferedWriter
        } else {
            bytes::Write::FileWriter
        };
        match bytes::write_text(ch, how, path, &[]) {
            Err(Fault::Thrown(ioe))
                if runtime::token_instanceof(ch, ioe.id, "java.io.IOException")? =>
            {
                let msg = match kind {
                    Output::Metrics => format!(
                        "Could not write metrics to file: {}",
                        runtime::file_absolute_path(ch, path)?
                    ),
                    Output::Target => {
                        return Err(throwable_from(
                            ch,
                            "htsjdk.samtools.util.RuntimeIOException",
                            &ioe,
                        ));
                    }
                    Output::Base => {
                        let uri = runtime::hts_path_uri_string(ch, path)?
                            .ok_or_else(|| Fault::Internal("missing file URI".into()))?;
                        format!("Error opening file for writing: {uri}")
                    }
                };
                Err(throwable(
                    ch,
                    "htsjdk.samtools.SAMException",
                    Some(&JavaString::of(&msg)),
                    Some(&ioe),
                ))
            }
            Err(f) => Err(f),
            Ok(()) => Err(Fault::Internal(
                "file became writable after failed open".into(),
            )),
        }
    }

    pub(in super::super) struct Table<'a, T: Transport> {
        ch: &'a mut Channel<T>,
        out: BufWriter<File>,
        kind: Output,
        decimals: BTreeMap<u64, JavaString>,
        pattern: String,
        args: Vec<Value>,
        text_units: usize,
    }

    impl<'a, T: Transport> Table<'a, T> {
        pub fn open(
            ch: &'a mut Channel<T>,
            path: &JavaString,
            kind: Output,
        ) -> Result<Self, Fault> {
            let file = match File::create(path.to_string_lossy()) {
                Ok(file) => file,
                Err(_) => failed_open(ch, path, kind)?,
            };
            Ok(Self {
                ch,
                out: BufWriter::new(file),
                kind,
                decimals: BTreeMap::new(),
                pattern: String::new(),
                args: Vec::new(),
                text_units: 0,
            })
        }

        fn metrics(
            clp: &'a mut Clp<'_, T>,
            path: &JavaString,
            class: &str,
            columns: &str,
        ) -> Result<Self, Fault> {
            let headers = clp.default_headers().to_vec();
            let mut out = Self::open(clp.ch, path, Output::Metrics)?;
            for header in headers {
                out.line(&format!(
                    "## htsjdk.samtools.metrics.StringHeader\n# {header}"
                ))?;
            }
            out.line(&format!("\n## METRICS CLASS\t{class}\n{columns}"))?;
            Ok(out)
        }

        fn check(&self, result: std::io::Result<()>) -> Result<(), Fault> {
            if self.kind == Output::Metrics {
                result.map_err(|e| Fault::Internal(format!("writing open metrics file: {e}")))?;
            }
            Ok(())
        }

        pub fn line(&mut self, text: &str) -> Result<(), Fault> {
            self.flush_rows()?;
            let result = writeln!(self.out, "{text}");
            self.check(result)
        }

        pub fn warning(&mut self, class: &str, msg: &str) -> Result<(), Fault> {
            runtime::log(
                self.ch,
                class,
                runtime::Level::Warning,
                None,
                &[Value::str(msg)],
            )
        }

        // Match FormatUtil's non-finite symbols and six-place HALF_DOWN
        // ties as in SinglePassSamProgram. Keep the cache bounded for panels.
        fn decimal(&mut self, bits: u64) -> Result<JavaString, Fault> {
            if let Some(text) = self.decimals.get(&bits) {
                return Ok(text.clone());
            }
            let x = f64::from_bits(bits);
            if !x.is_finite() {
                return Ok(JavaString::of(if x == f64::NEG_INFINITY {
                    "-?"
                } else {
                    "?"
                }));
            }
            let number = if (x * 128.) % 2. == 1. {
                x.next_down()
            } else {
                x
            };
            let text = runtime::decimal_format(self.ch, "0.######", number)?;
            if self.decimals.len() < 4096 {
                self.decimals.insert(bits, text.clone());
            }
            Ok(text)
        }

        pub fn row(&mut self, values: impl IntoIterator<Item = Value>) -> Result<(), Fault> {
            for (i, v) in values.into_iter().enumerate() {
                if i != 0 {
                    self.pattern.push('\t');
                }
                let arg = match v {
                    Value::Double(bits) => Value::Str(self.decimal(bits)?),
                    Value::Null => continue,
                    arg => arg,
                };
                if let Value::Str(s) = &arg {
                    self.text_units += s.0.len();
                    self.pattern.push_str("%s");
                } else {
                    self.pattern.push_str("%d");
                }
                self.args.push(arg);
            }
            self.pattern.push('\n');
            if self.args.len() >= 512 || self.text_units >= 65536 {
                self.flush_rows()?;
            }
            Ok(())
        }

        fn flush_rows(&mut self) -> Result<(), Fault> {
            if !self.pattern.is_empty() {
                let text = runtime::format(self.ch, &self.pattern, &self.args)?;
                let result = self.out.write_all(text.to_string_lossy().as_bytes());
                self.check(result)?;
                self.args.clear();
                self.pattern.clear();
                self.text_units = 0;
            }
            Ok(())
        }

        pub fn finish(mut self) -> Result<(), Fault> {
            self.flush_rows()?;
            let result = self.out.flush();
            self.check(result)
        }
    }
}
