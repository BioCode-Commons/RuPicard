//! Port of picard/arrays/CreateBafRegressMetricsFile.java (owner T07).
// Copyright (c) 2020 The Broad Institute. See licenses/picard-LICENSE.txt.

use super::baf_regress_metrics::BafRegressMetrics;
use crate::helpers::paths::absolute_path;
use crate::helpers::{
    exceptions::caused,
    exceptions::{self, picard_error},
};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{
    metrics::{Header, MetricsFile},
    util::{BufferedLineReader, FormatUtil, FormatValue, IOUtil},
};
use rupicard_jdk::java::lang::{double::parseDouble, integer::parseInt, j_str::JStr, math};
use std::{
    fs::File,
    io::{self, BufWriter, Write},
};

#[derive(Default)]
pub struct CreateBafRegressMetricsFile;

const HEADER: &str = "sample\testimate\tstderr\ttval\tpval\tcallrate\tNhom";

impl CreateBafRegressMetricsFile {
    pub const FILE_EXTENSION: &'static str = "bafregress_metrics";

    #[allow(non_snake_case)]
    pub fn doWork(input: &str, output: &str, headers: &MetricsFile<i32>) -> NativeResult<i32> {
        let output = check_paths(input, output, Self::FILE_EXTENSION)?;
        let read_error = |e: io::Error| {
            caused(
                picard_error("Error parsing bafRegress Output"),
                exceptions::error("java.io.IOException", e.to_string()),
            )
        };
        let mut reader = BufferedLineReader::new(File::open(input).map_err(read_error)?);
        let header = reader.readLine().map_err(read_error)?.ok_or_else(|| {
            exceptions::error(
                "java.lang.NullPointerException",
                "Cannot invoke \"String.equals(Object)\" because \"line\" is null",
            )
        })?;
        if header != HEADER {
            return Err(exceptions::error(
                "picard.PicardException",
                format!(
                    "Unrecognized header line: '{header}' in {}",
                    absolute_path(input.as_ref()).display()
                ),
            )
            .into());
        }

        let mut rows = Vec::new();
        while let Some(line) = reader.readLine().map_err(read_error)? {
            // String.split("\\s+") retains a leading empty field and drops
            // all trailing empty fields. An empty input has no match at all.
            let mut entries: Vec<_> = line.split(space).filter(|s| !s.is_empty()).collect();
            if line.is_empty() || (line.starts_with(space) && !entries.is_empty()) {
                entries.insert(0, "");
            }
            let [sample, estimate, stderr, tval, pval, rate, nhom] = entries.as_slice() else {
                let cause = format!(
                    "Invalid number of entries ({}) in line: {line}",
                    entries.len()
                );
                let cause = exceptions::error("java.io.IOException", cause);
                return Err(caused(picard_error("Error parsing bafRegress Output"), cause).into());
            };
            let estimate = double(estimate)?;
            let stderr = double(stderr)?;
            let tval = double(tval)?;
            let pval = double(pval)?;
            rows.push(BafRegressMetrics {
                SAMPLE: Some((*sample).to_owned()),
                ESTIMATE: estimate,
                STDERR: stderr,
                TVAL: tval,
                PVAL: pval,
                // Math.log10 accepts signed zero, negative inputs and NaN.
                LOG10_PVAL: math::log10(pval),
                CALL_RATE: double(rate)?,
                NHOM: integer(nhom)?,
            });
        }
        write_rows(
            &output,
            headers,
            BafRegressMetrics::BEAN,
            BafRegressMetrics::COLUMNS,
            rows.into_iter().map(BafRegressMetrics::into_values),
        )?;
        Ok(0)
    }
}

// These two array commands share the FileReader and numeric conventions.
pub(super) fn check_paths(input: &str, prefix: &str, extension: &str) -> NativeResult<String> {
    IOUtil::assertFileIsReadable(input)?;
    // java.io.File removes trailing separators except on the root itself.
    let trimmed = prefix.trim_end_matches('/');
    let basename = if !prefix.is_empty() && trimmed.is_empty() {
        "/"
    } else {
        trimmed
    };
    let output = format!("{basename}.{extension}");
    IOUtil::assertFileIsWritable(&output)?;
    Ok(output)
}

pub(super) fn space(c: char) -> bool {
    matches!(c, ' ' | '\t' | '\n' | '\x0b' | '\x0c' | '\r')
}

pub(super) fn double(text: &str) -> NativeResult<f64> {
    if text
        .bytes()
        .all(|b| matches!(b, b'0'..=b'9' | b'+' | b'-' | b'.' | b'e' | b'E'))
        && let Ok(value) = text.parse::<f64>()
    {
        return Ok(value);
    }
    Ok(parseDouble(&JStr::from(text))?)
}

pub(super) fn integer(text: &str) -> NativeResult<i32> {
    if let Ok(value) = text.parse::<i32>() {
        return Ok(value);
    }
    Ok(parseInt(&JStr::from(text))?)
}

/// MetricsFile layout for fixed columns and no histograms. Keep only typed
/// rows in memory while parsing, instead of allocating a separate schema
/// for every sample. Opening the output must wait for the last input row.
pub(super) fn write_rows<const N: usize>(
    path: &str,
    headers: &MetricsFile<i32>,
    bean: &str,
    columns: [&str; N],
    rows: impl ExactSizeIterator<Item = [FormatValue; N]>,
) -> NativeResult<()> {
    type Report = MetricsFile<i32>;
    let file = File::create(path).map_err(|_| {
        let absolute = absolute_path(path.as_ref());
        exceptions::error(
            "htsjdk.samtools.SAMException",
            format!("Could not write metrics to file: {}", absolute.display()),
        )
    })?;
    let mut writer = BufWriter::new(file);
    let write = || -> io::Result<()> {
        for h in headers.getHeaders() {
            writeln!(
                writer,
                "{}{}",
                Report::MAJOR_HEADER_PREFIX,
                h.getClassName()
            )?;
            writeln!(
                writer,
                "{}{}",
                Report::MINOR_HEADER_PREFIX,
                h.toString().as_deref().unwrap_or("null")
            )?;
        }
        writeln!(writer)?;
        if rows.len() != 0 {
            writeln!(writer, "{}{bean}", Report::METRIC_HEADER)?;
            writeln!(writer, "{}", columns.join("\t"))?;
            let format = FormatUtil::new();
            for row in rows {
                for (i, value) in row.iter().enumerate() {
                    writer.write_all(format.format(value).as_bytes())?;
                    writer.write_all(if i + 1 == N { b"\n" } else { b"\t" })?;
                }
            }
            writer.flush()?;
        }
        writer.write_all(b"\n\n")?;
        writer.flush()
    };
    write().map_err(|_| {
        exceptions::error(
            "htsjdk.samtools.SAMException",
            "Could not write metrics file.",
        )
    })?;
    Ok(())
}
