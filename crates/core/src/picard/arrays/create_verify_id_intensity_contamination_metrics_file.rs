//! Port of `picard/arrays/CreateVerifyIDIntensityContaminationMetricsFile.java` (owner: T07).

use super::verify_id_intensity_contamination_metrics::{BEAN, COLUMNS};
use crate::helpers::hts_metrics2::Report;
use crate::helpers::hts_records::{exception, file};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;
use ruhtsjdk::htsjdk::samtools::util::{BufferedLineReader, FormatUtil};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};
use std::fs::File;

const CLASS: &str = "picard.arrays.CreateVerifyIDIntensityContaminationMetricsFile";

#[derive(Default)]
pub struct CreateVerifyIDIntensityContaminationMetricsFile;

// The three Picard patterns are anchored. Whitespace can separate or
// follow fields but cannot precede the first field or follow the dashes.
fn fields(line: &str) -> Option<[&str; 4]> {
    let space = |c: char| matches!(c, ' ' | '\t' | '\x0b' | '\x0c' | '\n' | '\r');
    if line.starts_with(space) {
        return None;
    }
    let mut words = line.split(space).filter(|s| !s.is_empty());
    let parts = [words.next()?, words.next()?, words.next()?, words.next()?];
    words.next().is_none().then_some(parts)
}

// The LLK pattern allows '-' anywhere before the decimal point if
// the token ends in digits. Number conversion rejects malformed signs
// only after the entire row has matched.
fn decimal(s: &str, signed: bool) -> bool {
    if !s.is_ascii() || s.is_empty() {
        return false;
    }
    let (prefix, suffix) = match s.split_once('.') {
        Some(parts) => parts,
        None => s.split_at(s.len() - 1),
    };
    !suffix.is_empty()
        && suffix.bytes().all(|b| b.is_ascii_digit())
        && prefix
            .bytes()
            .all(|b| b.is_ascii_digit() || (signed && b == b'-'))
}

fn unrecognized<T: Transport>(ch: &mut Channel<T>, input: &JavaString, line: &str) -> Fault {
    match runtime::file_absolute_path(ch, input) {
        Ok(path) => picard_exception(
            ch,
            &JavaString::of(&format!("Unrecognized line: {line} in {path}")),
        ),
        Err(e) => e,
    }
}

fn next_line(reader: &mut BufferedLineReader<File>) -> Result<Option<String>, Fault> {
    reader
        .readLine()
        .map_err(|e| Fault::Internal(format!("reading VerifyIDIntensity: {e}")))
}

impl<T: Transport> Program<T> for CreateVerifyIDIntensityContaminationMetricsFile {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        // Input-regular preflight already established readability. Picard
        // checks the suffixed output before starting the input reader.
        let input = JavaString::of(&file(clp, CLASS, "INPUT")?);
        let prefix = file(clp, CLASS, "OUTPUT")?;
        let output = JavaString::of(&format!("{prefix}.verifyidintensity_metrics"));
        bytes::assert_file_is_writable(clp.ch, &output)?;
        let f = File::open(input.to_string_lossy())
            .map_err(|e| Fault::Internal(format!("input after preflight: {e}")))?;
        let mut reader = BufferedLineReader::new(f);
        for first in [true, false] {
            // The missing first and second lines both pass null to the
            // pattern matcher. Message observed with the pinned stock jar.
            let line = next_line(&mut reader)?.ok_or_else(|| {
                let message = concat!(
                    r#"Cannot invoke "java.lang.CharSequence.length()" "#,
                    r#"because "this.text" is null"#
                );
                exception(
                    clp.ch,
                    "java.lang.NullPointerException",
                    Some(message.into()),
                )
            })?;
            let valid = if first {
                fields(&line) == Some(["ID", "%Mix", "LLK", "LLK0"])
            } else {
                !line.is_empty() && line.bytes().all(|b| b == b'-')
            };
            if !valid {
                return Err(unrecognized(clp.ch, &input, &line));
            }
        }
        let mut report = Report::default();
        let parser = FormatUtil::new();
        while let Some(line) = next_line(&mut reader)? {
            let Some([id, pct, llk, llk0]) = fields(&line).filter(|[id, pct, llk, llk0]| {
                id.bytes().all(|b| b.is_ascii_digit())
                    && decimal(pct, false)
                    && decimal(llk, true)
                    && decimal(llk0, true)
            }) else {
                return Err(unrecognized(clp.ch, &input, &line));
            };
            let mut invalid = |s| exception(clp.ch, "java.lang.NumberFormatException", Some(s));
            report.rows.push(vec![
                Value::Int(parser.parseInt(id).map_err(&mut invalid)?),
                Value::double(parser.parseDouble(pct).map_err(&mut invalid)?),
                Value::double(parser.parseDouble(llk).map_err(&mut invalid)?),
                Value::double(parser.parseDouble(llk0).map_err(&mut invalid)?),
            ]);
        }
        report.write(clp, &output, BEAN, COLUMNS, "")?;
        Ok(0)
    }
}
