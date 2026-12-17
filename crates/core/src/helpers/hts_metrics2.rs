//! File, histogram and record adapters for the two multilevel collectors.
use super::hts_records::{self, Progress, exception, field};
use crate::picard::cmdline::command_line_program::Clp;
use crate::picard::picard_exception::{picard_exception, picard_exception_from, throwable};
use ruhtsjdk::htsjdk::samtools::reference::ReferenceSequenceFileWalker;
use ruhtsjdk::htsjdk::samtools::util::{Histogram, SequenceUtil};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMReadGroupRecord, SAMRecord, SamPairError, SamReader, SamReaderFactory,
    SortOrder, ValidationStringency,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{
    arguments::{self, Handle, Target},
    bytes, runtime,
};
use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{self, Write};

const SAM: &str = "htsjdk.samtools.SAMException";

/// MetricsFile.write(File). Only an unsuccessful create is replayed for
/// FileWriter's exception. Never retry writes on an open descriptor.
pub(crate) fn open_metrics<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
) -> Result<File, Fault> {
    match File::create(path.to_string_lossy()) {
        Ok(f) => Ok(f),
        Err(err) => match bytes::write_text(ch, bytes::Write::FileWriter, path, &[]) {
            Err(Fault::Thrown(ioe))
                if runtime::token_instanceof(ch, ioe.id, "java.io.IOException")? =>
            {
                let mut msg = JavaString::of("Could not write metrics to file: ");
                msg.0.extend(runtime::file_absolute_path(ch, path)?.0);
                Err(throwable(ch, SAM, Some(&msg), Some(&ioe)))
            }
            Err(f) => Err(f),
            Ok(()) => Err(Fault::Internal(format!("metrics open changed after {err}"))),
        },
    }
}

fn emit_metrics(mut file: File, data: &str) -> io::Result<()> {
    file.write_all(data.as_bytes())?;
    file.flush()
}

fn write_failure(e: io::Error) -> Fault {
    Fault::Internal(format!("writing open metrics file: {e}"))
}

pub(crate) fn write_metrics(file: File, data: &str) -> Result<(), Fault> {
    emit_metrics(file, data).map_err(write_failure)
}

// MultiLevelCollector assigns in fixed level order and, within a level,
// header insertion order. Keys are not tuples. A null header key gets a
// collector, but a record with a null key goes to the lazy "unknown" unit.
pub(crate) type Labels = [Option<String>; 3];

struct Level<C> {
    depth: usize,
    indices: BTreeMap<Option<String>, usize>,
    units: Vec<(Labels, C)>,
}

fn labels(group: &SAMReadGroupRecord) -> [Option<&str>; 3] {
    [
        group.getSample(),
        group.getLibrary(),
        group.getPlatformUnit(),
    ]
}

impl<C: Default> Level<C> {
    fn unit(&mut self, names: [Option<&str>; 3]) -> &mut C {
        let key = self
            .depth
            .checked_sub(1)
            .and_then(|i| names[i])
            .map(str::to_owned);
        let index = self.indices.entry(key).or_insert_with(|| {
            let id = std::array::from_fn(|i| {
                if i < self.depth {
                    names[i].map(str::to_owned)
                } else {
                    None
                }
            });
            self.units.push((id, C::default()));
            self.units.len() - 1
        });
        &mut self.units[*index].1
    }
}

pub(crate) struct Groups<C>(Vec<Level<C>>);
impl<C: Default> Groups<C> {
    pub(crate) fn new<T: Transport>(
        clp: &mut Clp<'_, T>,
        class: &str,
        header: &SAMFileHeader,
    ) -> Result<Self, Fault> {
        let Value::List(want) = field(clp, class, "METRIC_ACCUMULATION_LEVEL")? else {
            return Err(Fault::Internal("missing levels".into()));
        };
        Ok(Self::from_header(header, &want))
    }

    pub(crate) fn from_header(header: &SAMFileHeader, want: &[Value]) -> Self {
        let mut levels = vec![];
        for (depth, key) in ["ALL_READS", "SAMPLE", "LIBRARY", "READ_GROUP"]
            .iter()
            .enumerate()
        {
            if !want
                .iter()
                .any(|v| matches!(v, Value::Enum{name,..} if name.eq_str(key)))
            {
                continue;
            }
            let mut level = Level {
                depth,
                indices: BTreeMap::new(),
                units: vec![],
            };
            if depth == 0 {
                level.unit([None; 3]);
            } else {
                for rg in header.getReadGroups() {
                    level.unit(labels(rg));
                }
            }
            levels.push(level);
        }
        Self(levels)
    }
    pub(crate) fn accept(
        &mut self,
        record: &SAMRecord,
        mut add: impl FnMut(&mut C),
    ) -> Result<(), SamPairError> {
        let names = record.getReadGroup()?.map(labels).unwrap_or([None; 3]);
        for level in &mut self.0 {
            let missing = level.depth != 0 && names[level.depth - 1].is_none();
            add(level.unit(if missing { [Some("unknown"); 3] } else { names }));
        }
        Ok(())
    }
    pub(crate) fn all_reads(&self) -> Option<&C> {
        self.0
            .first()
            .filter(|level| level.depth == 0)
            .map(|level| &level.units[0].1)
    }

    pub(crate) fn units(&self) -> impl Iterator<Item = &(Labels, C)> {
        self.0.iter().flat_map(|l| &l.units)
    }
}

pub(crate) fn pair_error<T: Transport>(ch: &mut Channel<T>, e: SamPairError) -> Fault {
    exception(ch, e.className(), Some(e.getMessage().to_owned()))
}

pub(crate) trait Pass: Sized {
    const USES_NO_REF_READS: bool = true;
    fn setup<T: Transport>(
        clp: &mut Clp<'_, T>,
        header: &SAMFileHeader,
        input: &JavaString,
        output: &JavaString,
    ) -> Result<Self, Fault>;
    fn accept<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        record: &SAMRecord,
        bases: Option<&[u8]>,
    ) -> Result<(), Fault>;
    fn finish<T: Transport>(self, clp: &mut Clp<'_, T>, output: &JavaString) -> Result<(), Fault>;
}

// Bad LN in a companion dictionary escapes the stock reader and walker
// as NumberFormatException. RuHTSJDK retains only its message here.
fn reference_error<T: Transport>(
    ch: &mut Channel<T>,
    class: &str,
    message: Option<String>,
) -> Fault {
    if class == SAM
        && message
            .as_deref()
            .is_some_and(|s| s.starts_with("For input string: "))
    {
        return exception(ch, "java.lang.NumberFormatException", message);
    }
    exception(ch, class, message)
}

/// SinglePassSamProgram with header access, reference traversal and the
/// existing writer-independent ProgressLogger. The front checks inputs.
pub(crate) fn run<C: Pass, T: Transport>(clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
    const BASE: &str = "picard.analysis.SinglePassSamProgram";
    let input = JavaString::of(&hts_records::file(clp, BASE, "INPUT")?);
    let assume = field(clp, BASE, "ASSUME_SORTED")? == Value::Bool(true);
    let Value::Long(stop) = field(clp, BASE, "STOP_AFTER")? else {
        return Err(Fault::Internal("missing stop".into()));
    };
    let validation =
        ValidationStringency::valueOf(&hts_records::common(clp)?.validation_stringency)
            .map_err(Fault::Internal)?;
    let mut factory = SamReaderFactory::makeDefault();
    factory.setValidationStringency(validation);
    if let Some(path) = &clp.reference_sequence {
        factory
            .referenceSequence(path.to_string_lossy())
            .map_err(|e| reference_error(clp.ch, e.className(), e.getMessage()))?;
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
                reference_error(clp.ch, e.getClassName(), e.getMessage().map(str::to_owned))
            })?;
        let dictionary = header.getSequenceDictionary();
        if !dictionary.isEmpty()
            && let Err(e) = SequenceUtil::assertSequenceDictionariesEqual(
                dictionary,
                walker.getSequenceDictionary(),
            )
        {
            let cause = exception(clp.ch, e.className(), Some(e.getMessage()));
            let Fault::Thrown(token) = cause else {
                return Err(cause);
            };
            let msg = format!(
                "Sequence dictionary for ({}) does not match sequence dictionary for ({})",
                runtime::file_absolute_path(clp.ch, &input)?,
                runtime::file_absolute_path(clp.ch, path)?
            );
            return Err(picard_exception_from(clp.ch, &JavaString::of(&msg), &token));
        }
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
    let Value::Object { handle, .. } = field(clp, BASE, "output")? else {
        return Err(Fault::Internal("missing output collection".into()));
    };
    let value = arguments::field_get(
        clp.ch,
        Target::Object(Handle(handle)),
        "picard.cmdline.argumentcollections.RequiredOutputArgumentCollection",
        "OUTPUT",
    )?;
    runtime::release(clp.ch, handle)?;
    let Value::File(output) = value else {
        return Err(Fault::Internal("missing output".into()));
    };
    let mut collector = C::setup(clp, header, &input, &output)?;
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
                            exception(clp.ch, e.getClassName(), e.getMessage().map(str::to_owned))
                        })?
                        .getBases(),
                )
            }
        } else {
            None
        };
        collector.accept(clp.ch, &rec, bases)?;
        progress.record(clp.ch, BASE, "Processed", &rec)?;
        if (stop > 0 && progress.count >= stop)
            || (!C::USES_NO_REF_READS
                && rec
                    .getReferenceIndex()
                    .map_err(|e| pair_error(clp.ch, e.into()))?
                    == -1)
        {
            break;
        }
    }
    let _ = reader.close();
    collector.finish(clp, &output)?;
    Ok(0)
}

/// Multilevel beans include nullable labels and undefined statistics.
/// Retain the JVM formatting and the HALF_DOWN tie correction from the
/// numeric sink in SinglePassSamProgram. Batch whole rows for FORMAT.
#[derive(Default)]
pub(crate) struct Report {
    pub rows: Vec<Vec<Value>>,
    pub histograms: Vec<(String, Histogram<i32>)>,
}

impl Report {
    pub(crate) fn write<T: Transport>(
        &self,
        clp: &mut Clp<'_, T>,
        output: &JavaString,
        bean: &str,
        columns: &str,
        key: &str,
    ) -> Result<(), Fault> {
        let file = open_metrics(clp.ch, output)?;
        let mut text = String::new();
        for h in clp.default_headers() {
            text.push_str(&format!("## htsjdk.samtools.metrics.StringHeader\n# {h}\n"));
        }
        text.push('\n');
        let mut decimals = BTreeMap::new();
        if !self.rows.is_empty() {
            text.push_str(&format!("## METRICS CLASS\t{bean}\n{columns}\n"));
            for row in &self.rows {
                format_row(clp.ch, &mut text, &mut decimals, row.clone())?;
            }
        }
        text.push('\n');
        let columns: Vec<_> = self
            .histograms
            .iter()
            .filter(|(_, h)| !h.isEmpty())
            .collect();
        if !columns.is_empty() {
            text.push_str(&format!("## HISTOGRAM\tjava.lang.Integer\n{key}"));
            let mut keys = BTreeSet::new();
            for (name, h) in &columns {
                text.push('\t');
                text.push_str(name);
                keys.extend(h.keySet().copied());
            }
            text.push('\n');
            for k in keys {
                let mut row = vec![Value::Int(k)];
                row.extend(
                    columns
                        .iter()
                        .map(|(_, h)| Value::double(h.get(&k).map_or(0., |b| b.getValue()))),
                );
                format_row(clp.ch, &mut text, &mut decimals, row)?;
            }
        }
        text.push('\n');
        // MetricsFile.write(Writer) wraps a write failure differently
        // from a failed open. Preserve the prefix on the original file.
        match emit_metrics(file, &text) {
            Err(e) if e.kind() == io::ErrorKind::FileTooLarge => {
                let cause = runtime::new_throwable(
                    clp.ch,
                    "java.io.IOException",
                    runtime::Arguments::Message(Some(&JavaString::of("File too large"))),
                )?;
                Err(throwable(
                    clp.ch,
                    SAM,
                    Some(&JavaString::of("Could not write metrics file.")),
                    Some(&cause),
                ))
            }
            result => result.map_err(write_failure),
        }
    }
}

fn format_row<T: Transport>(
    ch: &mut Channel<T>,
    text: &mut String,
    decimals: &mut BTreeMap<u64, JavaString>,
    mut row: Vec<Value>,
) -> Result<(), Fault> {
    let mut fmt = String::new();
    for (i, v) in row.iter_mut().enumerate() {
        if i > 0 {
            fmt.push('\t');
        }
        if let Value::Double(bits) = v {
            let x = f64::from_bits(*bits);
            if let std::collections::btree_map::Entry::Vacant(e) = decimals.entry(*bits) {
                let t = if !x.is_finite() {
                    JavaString::of(if x == f64::NEG_INFINITY { "-?" } else { "?" })
                } else {
                    // The pinned JVM operation lacks a rounding-mode argument.
                    // At ±5e-7 stock prints one unit, unlike the default
                    // DecimalFormat operation (extra-round, state-text.tsv).
                    // Exact binary ties at six places are odd multiples of
                    // 1/128. Select the lower magnitude there for HALF_DOWN.
                    let n = if x.abs() == 0.0000005 {
                        x.abs().next_up().copysign(x)
                    } else if (x.abs() * 128.) % 2. == 1. {
                        x.abs().next_down().copysign(x)
                    } else {
                        x
                    };
                    runtime::decimal_format(ch, "0.######", n)?
                };
                e.insert(t);
            }
            *v = Value::Str(decimals[bits].clone());
        }
        fmt.push_str(if matches!(v, Value::Str(_)) {
            "%s"
        } else {
            "%d"
        });
    }
    fmt.push('\n');
    text.push_str(&runtime::format(ch, &fmt, &row)?.to_string_lossy());
    Ok(())
}

/// Both multilevel collectors pass the input basename and absolute output
/// names to the jar's R resource. Check writability during setup, then
/// invoke the script only after the metrics file has been closed.
pub(crate) struct Plot {
    input: JavaString,
    path: JavaString,
}

impl Plot {
    pub(crate) fn path<T: Transport>(
        clp: &mut Clp<'_, T>,
        class: &str,
        name: &str,
    ) -> Result<Option<JavaString>, Fault> {
        match field(clp, class, name)? {
            Value::File(path) => Ok(Some(path)),
            Value::Null => Ok(None),
            _ => Err(Fault::Internal(format!("invalid {name}"))),
        }
    }

    pub(crate) fn setup<T: Transport>(
        clp: &mut Clp<'_, T>,
        class: &str,
        name: &str,
        input: &JavaString,
    ) -> Result<Option<Self>, Fault> {
        let Some(path) = Self::path(clp, class, name)? else {
            return Ok(None);
        };
        bytes::assert_file_is_writable(clp.ch, &path)?;
        Ok(Some(Self {
            input: input.clone(),
            path,
        }))
    }

    pub(crate) fn draw<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        script: &str,
        output: &JavaString,
        width: Option<i32>,
    ) -> Result<(), Fault> {
        use crate::picard::util::r_executor::{Process, execute_from_classpath};
        let metrics = runtime::file_absolute_path(ch, output)?;
        let path = runtime::file_absolute_path(ch, &self.path)?
            .to_string_exact()
            .ok_or_else(|| Fault::Internal("invalid histogram path".into()))?;
        let mut args = vec![
            metrics,
            JavaString::of(&path.replace('%', "%%")),
            bytes::file_name(ch, &self.input)?,
        ];
        if let Some(n) = width {
            args.push(runtime::to_string(ch, &Value::Int(n))?);
        }
        let code = execute_from_classpath(ch, &mut Process, script, &args)?;
        if code != 0 {
            return Err(picard_exception(
                ch,
                &JavaString::of(&format!("R script {script} failed with return code {code}")),
            ));
        }
        Ok(())
    }
}
