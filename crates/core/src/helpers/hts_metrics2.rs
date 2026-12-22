//! Barcode metric report formatting for the remaining transport adapter.
use crate::picard::cmdline::command_line_program::Clp;
use crate::picard::picard_exception::throwable;
use ruhtsjdk::htsjdk::samtools::util::Histogram;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};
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
