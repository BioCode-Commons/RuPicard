//! Port of `picard/arrays/illumina/CompareGtcFiles.java` (owner: T32B).

use super::infinium_gtc_file::{self, Field, Gtc};
use crate::{
    helpers::{hts_records::exception, hts_vcf::file, hts_vcf2::inputs},
    picard::{
        cmdline::command_line_program::{Clp, Program},
        picard_exception::{picard_exception_from, throwable_from},
    },
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    bytes,
    runtime::{self, Level},
};

const CLASS: &str = "picard.arrays.illumina.CompareGtcFiles";

#[derive(Default)]
pub struct CompareGtcFiles;

fn zero(v: &Value) -> bool {
    matches!(v, Value::Int(0) | Value::Float(0))
}

fn floats<T: Transport>(ch: &mut Channel<T>, a: &[f32], b: &[f32]) -> Result<usize, Fault> {
    let mut count = 0;
    for (a, b) in a.chunks(256).zip(b.chunks(256)) {
        let mut pairs = vec![];
        for (&x, &y) in a.iter().zip(b) {
            if x.is_nan() || y.is_nan() {
                count += usize::from(x.is_nan() != y.is_nan())
            } else if x != y || x.is_infinite() {
                pairs.extend([x as f64, y as f64])
            }
        }
        if !pairs.is_empty() {
            count += runtime::scale_down(ch, 3, &pairs)?
                .as_chunks::<2>()
                .0
                .iter()
                .filter(|p| p[0] != p[1])
                .count();
        }
    }
    Ok(count)
}

fn compare<T: Transport>(ch: &mut Channel<T>, a: Gtc, b: Gtc) -> Result<i32, Fault> {
    let mut errors = vec![];
    let methods = runtime::zero_arg_methods(ch, "picard.arrays.illumina.InfiniumGTCFile")?;
    for name in methods {
        let Some(key) = name.strip_prefix("get") else {
            continue;
        };
        if matches!(
            key,
            "Class"
                | "AutoCallDate"
                | "ImagingDate"
                | "NumberOfEntries"
                | "SampleName"
                | "SamplePlate"
                | "SampleWell"
        ) {
            continue;
        }
        let first = a.fields.get(key);
        let second = b.fields.get(key);
        let warn = |ch: &mut Channel<T>, msg: String| {
            runtime::log(ch, CLASS, Level::Warning, None, &[Value::str(&msg)])
        };
        let (Some(x), Some(y)) = (first, second) else {
            if key.starts_with('P') && (key.ends_with("Green") || key.ends_with("Red")) {
                let color = if key.ends_with("Green") {
                    "green"
                } else {
                    "red"
                };
                let message = format!(
                    "Cannot read field \"{}\" because \"this.{color}IntensityPercentiles\" is null",
                    key[..3].to_ascii_lowercase()
                );
                return Err(
                    match exception(ch, "java.lang.NullPointerException", Some(message)) {
                        Fault::Thrown(e) => {
                            throwable_from(ch, "java.lang.reflect.InvocationTargetException", &e)
                        }
                        f => f,
                    },
                );
            }
            let msg = if first.is_none() && second.is_none() {
                format!("Field {name} is missing from both files.  Strange.")
            } else {
                format!("Field {name} is missing from one of the files. Version mismatch likely")
            };
            warn(ch, msg)?;
            continue;
        };
        let (left, right, diff) = match (x, y) {
            (Field::Scalar(x), Field::Scalar(y)) => {
                if zero(x) != zero(y) {
                    warn(
                        ch,
                        format!("Field {name} is not in both files. Version mismatch likely"),
                    )?;
                    continue;
                }
                let equal = match (x, y) {
                    (Value::Double(a), Value::Double(b)) => {
                        a == b || (f64::from_bits(*a).is_nan() && f64::from_bits(*b).is_nan())
                    }
                    (Value::Float(a), Value::Float(b)) => {
                        a == b || (f32::from_bits(*a).is_nan() && f32::from_bits(*b).is_nan())
                    }
                    _ => x == y,
                };
                if !equal {
                    errors.push(runtime::format(
                        ch,
                        "%s does not match ( %s vs %s )",
                        &[Value::str(&name), x.clone(), y.clone()],
                    )?);
                    continue;
                }
                (0, 0, 0)
            }
            (Field::Integers(x), Field::Integers(y)) => (
                x.len(),
                y.len(),
                x.iter().zip(y).filter(|(a, b)| a != b).count(),
            ),
            (Field::Bases(x), Field::Bases(y)) => (
                x.len(),
                y.len(),
                x.iter()
                    .flatten()
                    .zip(y.iter().flatten())
                    .filter(|(a, b)| a != b)
                    .count(),
            ),
            (Field::Floats(x), Field::Floats(y)) => (
                x.len(),
                y.len(),
                if x.len() == y.len() {
                    floats(ch, x, y)?
                } else {
                    0
                },
            ),
            _ => return Err(Fault::Internal(format!("incompatible GTC fields at {key}"))),
        };
        if left != right {
            errors.push(runtime::format(
                ch,
                "%s do not match. Arrays of different lengths. ( %d vs %d )",
                &[
                    Value::str(&name),
                    Value::Int(left as i32),
                    Value::Int(right as i32),
                ],
            )?);
        } else if diff > 0 {
            errors.push(runtime::format(
                ch,
                "%s do not match. %d elements of the array differ.",
                &[Value::str(&name), Value::Int(diff as i32)],
            )?);
        } else {
            runtime::log(
                ch,
                CLASS,
                Level::Info,
                None,
                &[Value::str(&format!("{name} IDENTICAL"))],
            )?;
        }
    }
    let exit = i32::from(!errors.is_empty());
    for error in errors {
        runtime::log(ch, CLASS, Level::Error, None, &[Value::Str(error)])?;
    }
    Ok(exit)
}

impl<T: Transport> Program<T> for CompareGtcFiles {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let paths = inputs(clp, CLASS)?;
        let bpm = file(clp, CLASS, "ILLUMINA_BEAD_POOL_MANIFEST_FILE")?;
        let ch = &mut *clp.ch;
        for path in paths.iter().chain([&bpm]) {
            bytes::assert_file_is_readable(ch, path)?;
        }
        let [first, second] = paths.as_slice() else {
            return Err(Fault::Internal("expected two GTC files".into()));
        };
        let result = (|| {
            let a = infinium_gtc_file::load(ch, first, &bpm)?;
            let b = infinium_gtc_file::load(ch, second, &bpm)?;
            compare(ch, a, b)
        })();
        match result {
            Err(Fault::Thrown(e))
                if runtime::token_instanceof(ch, e.id, "java.lang.Exception")? =>
            {
                Err(picard_exception_from(
                    ch,
                    &JavaString::of("File error: "),
                    &e,
                ))
            }
            other => other,
        }
    }
}
