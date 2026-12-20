//! CreateBafRegressMetricsFile. The output argument is a prefix. Stock
//! checks the derived path first but does not truncate until all rows parse.
use crate::helpers::{
    hts_records::{exception, file},
    hts_wgs::{Metrics, caps},
};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::{picard_exception, picard_exception_from};
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{
    bytes,
    functions::{self, Function},
    runtime::{self, Number},
};
use std::fs::File;
use std::io::{BufRead, BufReader};

const CLASS: &str = "picard.arrays.CreateBafRegressMetricsFile";
const HEADER: &str = "sample\testimate\tstderr\ttval\tpval\tcallrate\tNhom";
const COLUMNS: &str = "SAMPLE\tESTIMATE\tSTDERR\tTVAL\tPVAL\tLOG10_PVAL\tCALL_RATE\tNHOM";

#[derive(Default)]
pub struct CreateBafRegressMetricsFile;

struct Row {
    sample: JavaString,
    estimate: f64,
    stderr: f64,
    tval: f64,
    pval: f64,
    call_rate: f64,
    nhom: i32,
}

// Read the common decimal subset locally. Ask the JVM about any
// nondecimal spelling, overflow of an integer or malformed number, so
// the NumberFormatException (when present) is the original one.
fn double<T: Transport>(ch: &mut Channel<T>, s: &JavaString) -> Result<f64, Fault> {
    let text = s.to_string_lossy();
    if text
        .bytes()
        .all(|b| matches!(b, b'0'..=b'9' | b'+' | b'-' | b'.' | b'e' | b'E'))
        && let Ok(x) = text.parse::<f64>()
    {
        return Ok(x);
    }
    match runtime::parse_number(ch, Number::Double, s)? {
        Value::Double(bits) => Ok(f64::from_bits(bits)),
        _ => Err(Fault::Internal("expected double".into())),
    }
}
fn integer<T: Transport>(ch: &mut Channel<T>, s: &JavaString) -> Result<i32, Fault> {
    if let Ok(n) = s.to_string_lossy().parse::<i32>() {
        return Ok(n);
    }
    match runtime::parse_number(ch, Number::Integer, s)? {
        Value::Int(n) => Ok(n),
        _ => Err(Fault::Internal("expected integer".into())),
    }
}

fn parse<T: Transport>(
    ch: &mut Channel<T>,
    limits: &Caps,
    lines: &[JavaString],
    rows: &mut Vec<Row>,
) -> Result<(), Fault> {
    let split = functions::split(ch, limits, r"\s+", None, lines)?;
    for (line, fields) in lines.iter().zip(split.values) {
        let [sample, estimate, stderr, tval, pval, rate, nhom] = fields.as_slice() else {
            let msg = runtime::format(
                ch,
                "Invalid number of entries (%d) in line: %s",
                &[Value::Int(fields.len() as i32), Value::Str(line.clone())],
            )?;
            return Err(
                match exception(ch, "java.io.IOException", Some(msg.to_string_lossy())) {
                    Fault::Thrown(cause) => picard_exception_from(
                        ch,
                        &JavaString::of("Error parsing bafRegress Output"),
                        &cause,
                    ),
                    fault => fault,
                },
            );
        };
        rows.push(Row {
            sample: sample.clone(),
            estimate: double(ch, estimate)?,
            stderr: double(ch, stderr)?,
            tval: double(ch, tval)?,
            pval: double(ch, pval)?,
            call_rate: double(ch, rate)?,
            nhom: integer(ch, nhom)?,
        });
    }
    match split.thrown {
        Some(e) => Err(Fault::Thrown(e)),
        None => Ok(()),
    }
}

impl<T: Transport> Program<T> for CreateBafRegressMetricsFile {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = file(clp, CLASS, "INPUT")?;
        let prefix = file(clp, CLASS, "OUTPUT")?;
        let output = JavaString::of(&format!("{prefix}.bafregress_metrics"));
        bytes::assert_file_is_writable(clp.ch, &output)?;
        // input-regular preflight opens this file. There is no FileReader
        // service to reproduce a subsequent filesystem failure.
        let read_error = |e| Fault::Internal(format!("reading {input}: {e}"));
        let reader = BufReader::new(File::open(&input).map_err(read_error)?);
        let limits = caps(clp.ch)?;
        let mut rows = Vec::new();
        let mut pending = Vec::new();
        let mut header = false;
        for bytes in reader.split(b'\n') {
            let bytes = bytes.map_err(read_error)?;
            let chunk = String::from_utf8_lossy(bytes.strip_suffix(b"\r").unwrap_or(&bytes));
            for line in chunk.split('\r') {
                if !header {
                    if line != HEADER {
                        let abs = runtime::file_absolute_path(clp.ch, &JavaString::of(&input))?;
                        let msg =
                            JavaString::of(&format!("Unrecognized header line: '{line}' in {abs}"));
                        return Err(picard_exception(clp.ch, &msg));
                    }
                    header = true;
                } else {
                    pending.push(JavaString::of(line));
                    if pending.len() >= 1024 {
                        parse(clp.ch, &limits, &pending, &mut rows)?;
                        pending.clear();
                    }
                }
            }
        }
        if !header {
            return Err(exception(
                clp.ch,
                "java.lang.NullPointerException",
                Some("Cannot invoke \"String.equals(Object)\" because \"line\" is null".into()),
            ));
        }
        parse(clp.ch, &limits, &pending, &mut rows)?;
        // Math.log10 has no side effects or exception for any parsed input.
        let values: Vec<_> = rows.iter().map(|row| row.pval).collect();
        let logs = functions::math(clp.ch, &limits, Function::Log10, &values)?;
        let mut out = Metrics::open(clp, &output)?;
        if !rows.is_empty() {
            out.bean("picard.arrays.BafRegressMetrics", COLUMNS)?;
        }
        for (r, log) in rows.into_iter().zip(logs) {
            out.row([
                Value::Str(r.sample),
                Value::double(r.estimate),
                Value::double(r.stderr),
                Value::double(r.tval),
                Value::double(r.pval),
                Value::double(log),
                Value::double(r.call_rate),
                Value::Int(r.nhom),
            ])?;
        }
        out.finish(false)?;
        Ok(0)
    }
}
