//! Port of picard/arrays/CreateVerifyIDIntensityContaminationMetricsFile.java (owner T07).
// Copyright (c) 2019 The Broad Institute. See licenses/picard-LICENSE.txt.

use super::{
    create_baf_regress_metrics_file::{check_paths, double, integer, space, write_rows},
    verify_id_intensity_contamination_metrics::VerifyIDIntensityContaminationMetrics as Metrics,
};
use crate::helpers::paths::absolute_path;
use crate::helpers::{
    exceptions::caused,
    exceptions::{self, picard_error},
};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{metrics::MetricsFile, util::BufferedLineReader};
use std::{fs::File, io};

#[derive(Default)]
pub struct CreateVerifyIDIntensityContaminationMetricsFile;

#[allow(non_snake_case)]
impl CreateVerifyIDIntensityContaminationMetricsFile {
    pub const FILE_EXTENSION: &'static str = "verifyidintensity_metrics";

    pub fn doWork(input: &str, output: &str, headers: &MetricsFile<i32>) -> NativeResult<i32> {
        let output = check_paths(input, output, Self::FILE_EXTENSION)?;
        let read_error = |e: io::Error| {
            caused(
                picard_error("Error parsing VerifyIDIntensity Output"),
                exceptions::error("java.io.IOException", e.to_string()),
            )
        };
        let mut reader = BufferedLineReader::new(File::open(input).map_err(read_error)?);
        let header = reader.readLine().map_err(read_error)?;
        Self::lineMatch(
            header.as_deref(),
            |s| (fields(s) == Some(["ID", "%Mix", "LLK", "LLK0"])).then_some(()),
            input,
        )?;
        let separator = reader.readLine().map_err(read_error)?;
        Self::lineMatch(
            separator.as_deref(),
            |s| (!s.is_empty() && s.bytes().all(|b| b == b'-')).then_some(()),
            input,
        )?;

        let mut rows = Vec::new();
        while let Some(line) = reader.readLine().map_err(read_error)? {
            let [id, pct, llk, llk0] = Self::lineMatch(
                Some(&line),
                |s| {
                    fields(s).filter(|[id, pct, llk, llk0]| {
                        id.bytes().all(|b| b.is_ascii_digit())
                            && decimal(pct, false)
                            && decimal(llk, true)
                            && decimal(llk0, true)
                    })
                },
                input,
            )?;
            rows.push(Metrics {
                ID: integer(id)?,
                // Double.valueOf on the same group repeats this exact parse.
                PCT_MIX: double(pct)?,
                LLK: double(llk)?,
                LLK0: double(llk0)?,
            });
        }
        write_rows(
            &output,
            headers,
            Metrics::BEAN,
            Metrics::COLUMNS,
            rows.into_iter().map(Metrics::into_values),
        )?;
        Ok(0)
    }

    fn lineMatch<'a, T>(
        line: Option<&'a str>,
        pattern: impl FnOnce(&'a str) -> Option<T>,
        input: &str,
    ) -> NativeResult<T> {
        let text = line.ok_or_else(|| {
            exceptions::error(
                "java.lang.NullPointerException",
                "Cannot invoke \"java.lang.CharSequence.length()\" because \"this.text\" is null",
            )
        })?;
        if let Some(captures) = pattern(text) {
            return Ok(captures);
        }
        Err(exceptions::error(
            "picard.PicardException",
            format!(
                "Unrecognized line: {text} in {}",
                absolute_path(input.as_ref()).display()
            ),
        )
        .into())
    }
}

// Both four-column patterns allow trailing whitespace but anchor the
// first group to the beginning of the line.
fn fields(line: &str) -> Option<[&str; 4]> {
    if line.starts_with(space) {
        return None;
    }
    let mut words = line.split(space).filter(|s| !s.is_empty());
    let parts = [words.next()?, words.next()?, words.next()?, words.next()?];
    words.next().is_none().then_some(parts)
}

// In the two LLK groups, [-0-9]* can include multiple or misplaced minus
// signs. Only numeric conversion rejects those, after the whole row matches.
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
