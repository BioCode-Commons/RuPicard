//! Port of `picard/illumina/ExtractBarcodesProgram.java` (owner: T33C).
// See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]
use super::{
    barcode_extractor::{BarcodeExtractor, MetricRef, locked},
    barcode_metric::BarcodeMetric,
    distance_metric::DistanceMetric,
    parser::{
        read_structure::ReadStructure, read_type::ReadType,
        readers::bcl_quality_evaluation_strategy::BclQualityEvaluationStrategy,
    },
};
use crate::helpers::exceptions;
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    metrics::multilevel_metrics::MetricBean,
    util::{
        illumina_util::IlluminaUtil,
        tabbed_text_file_with_header_parser::TabbedTextFileWithHeaderParser,
    },
};
use ruhtsjdk::htsjdk::samtools::metrics::MetricsFile;
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JResult};
use std::{
    collections::HashSet,
    sync::{Arc, Mutex},
};

pub const BARCODE_COLUMN: &str = "barcode";
pub const BARCODE_SEQUENCE_COLUMN: &str = "barcode_sequence";
pub const BARCODE_NAME_COLUMN: &str = "barcode_name";
pub const LIBRARY_NAME_COLUMN: &str = "library_name";
pub const BARCODE_PREFIXES: [&str; 2] = [BARCODE_SEQUENCE_COLUMN, BARCODE_COLUMN];
pub type BarcodeMetrics = Vec<(JStr, MetricRef)>;

pub(super) fn put(map: &mut BarcodeMetrics, key: JStr, metric: BarcodeMetric) {
    let value = Arc::new(Mutex::new(metric));
    if let Some(entry) = map.iter_mut().find(|(k, _)| *k == key) {
        entry.1 = value;
    } else {
        map.push((key, value));
    }
}

pub(super) fn row(name: Option<&str>, library: Option<&str>, parts: &[JStr]) -> BarcodeMetric {
    BarcodeMetric::new(
        name.map(JStr::from).as_ref(),
        library.map(JStr::from).as_ref(),
        &joined(parts, "-"),
        parts,
    )
}

fn joined(parts: &[JStr], delimiter: &str) -> JStr {
    let parts: Vec<_> = parts.iter().cloned().map(Some).collect();
    IlluminaUtil::stringSeqsToString(Some(&parts), Some(&JStr::from(delimiter)))
        .expect("the barcodes are not null")
}

pub struct ExtractBarcodesProgram {
    pub DISTANCE_MODE: Option<DistanceMetric>,
    pub MAX_MISMATCHES: i32,
    pub MIN_MISMATCH_DELTA: i32,
    pub MAX_NO_CALLS: i32,
    pub MINIMUM_BASE_QUALITY: i32,
    pub MINIMUM_QUALITY: i32,
    /// Null in Java until the parser of the arguments makes a list.
    pub LANE: Option<Vec<i32>>,
    pub READ_STRUCTURE: Option<String>,
    pub COMPRESS_OUTPUTS: bool,
    pub BASECALLS_DIR: Option<String>,
    pub METRICS_FILE: Option<String>,
    pub INPUT_PARAMS_FILE: Option<String>,
    pub barcodeToMetrics: BarcodeMetrics,
    pub bclQualityEvaluationStrategy: Arc<BclQualityEvaluationStrategy>,
    pub noMatchMetric: Option<MetricRef>,
    pub inputReadStructure: Option<ReadStructure>,
    pub headers: MetricsFile<i32>,
}

impl Default for ExtractBarcodesProgram {
    fn default() -> Self {
        let min = BclQualityEvaluationStrategy::ILLUMINA_ALLEGED_MINIMUM_QUALITY;
        Self {
            DISTANCE_MODE: Some(DistanceMetric::HAMMING),
            MAX_MISMATCHES: 1,
            MIN_MISMATCH_DELTA: 1,
            MAX_NO_CALLS: 2,
            MINIMUM_BASE_QUALITY: 0,
            MINIMUM_QUALITY: min,
            LANE: None,
            READ_STRUCTURE: None,
            COMPRESS_OUTPUTS: false,
            BASECALLS_DIR: None,
            METRICS_FILE: None,
            INPUT_PARAMS_FILE: None,
            barcodeToMetrics: Vec::new(),
            bclQualityEvaluationStrategy: Arc::new(BclQualityEvaluationStrategy::new(min)),
            noMatchMetric: None,
            inputReadStructure: None,
            headers: MetricsFile::new(),
        }
    }
}

impl ExtractBarcodesProgram {
    /// `for (Integer lane : LANE)`.
    pub(super) fn lanes_for_iteration(&self) -> JResult<&[i32]> {
        self.lanes("iterator")
    }
    /// `LANE.stream()`.
    pub(super) fn lanes_for_stream(&self) -> JResult<&[i32]> {
        self.lanes("stream")
    }
    fn lanes(&self, call: &str) -> JResult<&[i32]> {
        self.LANE.as_deref().ok_or_else(|| {
            exceptions::null(format!(
                r#"Cannot invoke "java.util.List.{call}()" because "this.LANE" is null"#
            ))
        })
    }

    pub fn createBarcodeExtractor(&mut self) -> NativeResult<BarcodeExtractor> {
        let structure = self.inputReadStructure.as_ref().ok_or_else(|| {
            exceptions::error(
                "java.lang.NullPointerException",
                r#"Cannot read field "sampleBarcodes" because "this.inputReadStructure" is null"#,
            )
        })?;
        let parts = BarcodeExtractor::generateNoMatchBarcode(structure)?;
        let parts: Vec<_> = parts.iter().map(|part| JStr::from(part.as_str())).collect();
        let no_match = Arc::new(Mutex::new(row(None, None, &parts)));
        self.noMatchMetric = Some(no_match.clone());
        let values: Vec<_> = self
            .barcodeToMetrics
            .iter()
            .map(|(_, v)| v.clone())
            .collect();
        let mode=self.DISTANCE_MODE.ok_or_else(|| exceptions::error("java.lang.NullPointerException", r#"Cannot invoke "picard.illumina.DistanceMetric.distance(picard.util.BarcodeEditDistanceQuery)" because "this.distanceMode" is null"#))?;
        Ok(BarcodeExtractor::new(
            &values,
            &no_match,
            structure,
            self.MAX_NO_CALLS,
            self.MAX_MISMATCHES,
            self.MIN_MISMATCH_DELTA,
            self.MINIMUM_BASE_QUALITY,
            mode,
        )?)
    }

    pub fn customCommandLineValidation(&mut self) -> NativeResult<Vec<String>> {
        self.inputReadStructure = Some(ReadStructure::parse(self.READ_STRUCTURE.as_deref())?);
        let mut messages = Vec::new();
        if let Some(input) = self.INPUT_PARAMS_FILE.as_deref() {
            (self.barcodeToMetrics, messages) =
                Self::parseInputFile(input, self.inputReadStructure.as_ref().unwrap())?;
            if self.barcodeToMetrics.is_empty() {
                messages.push("No barcodes have been specified.".to_owned());
            }
        }
        Ok(messages)
    }

    pub fn collectErrorMessages(
        &self,
        messages: &mut Vec<String>,
        super_errors: Option<&[String]>,
    ) -> Option<Vec<String>> {
        if let Some(more) = super_errors {
            messages.extend_from_slice(more);
        }
        (!messages.is_empty()).then(|| messages.clone())
    }

    pub fn outputMetrics(&self) -> NativeResult<()> {
        let mut file = MetricsFile::<i32>::new();
        for header in self.headers.getHeaders() {
            file.addHeader(header.clone());
        }
        for (_, metric) in &self.barcodeToMetrics {
            file.addMetric(locked(metric).to_metric_base());
        }
        let no_match = self
            .noMatchMetric
            .as_ref()
            .ok_or("java.lang.NullPointerException")?;
        file.addMetric(locked(no_match).to_metric_base());
        file.writeFile(
            self.METRICS_FILE
                .as_deref()
                .ok_or("java.lang.NullPointerException")?,
        )?;
        Ok(())
    }

    pub fn finalizeMetrics(metrics: &[(JStr, MetricRef)], no_match: &MetricRef) {
        let mut no_match = locked(no_match);
        let mut total = no_match.READS;
        let mut total_pf = no_match.PF_READS;
        let mut assigned = 0i64;
        for (_, m) in metrics {
            let m = locked(m);
            total = total.wrapping_add(m.READS);
            total_pf = total_pf.wrapping_add(m.PF_READS);
            assigned = assigned.wrapping_add(m.PF_READS);
        }
        if total > 0 {
            let x = no_match.READS as f64 / total as f64;
            no_match.PCT_MATCHES = x;
            let mut best = 0.;
            for (_, m) in metrics {
                let mut m = locked(m);
                m.PCT_MATCHES = m.READS as f64 / total as f64;
                if m.PCT_MATCHES > best {
                    best = m.PCT_MATCHES;
                }
            }
            if best > 0. {
                no_match.RATIO_THIS_BARCODE_TO_BEST_BARCODE_PCT = x / best;
                for (_, m) in metrics {
                    let mut m = locked(m);
                    m.RATIO_THIS_BARCODE_TO_BEST_BARCODE_PCT = m.PCT_MATCHES / best;
                }
            }
        }
        if total_pf > 0 {
            let x = no_match.PF_READS as f64 / total_pf as f64;
            no_match.PF_PCT_MATCHES = x;
            let mut best = 0.;
            for (_, m) in metrics {
                let mut m = locked(m);
                m.PF_PCT_MATCHES = m.PF_READS as f64 / total_pf as f64;
                if m.PF_PCT_MATCHES > best {
                    best = m.PF_PCT_MATCHES;
                }
            }
            if best > 0. {
                no_match.PF_RATIO_THIS_BARCODE_TO_BEST_BARCODE_PCT = x / best;
                for (_, m) in metrics {
                    let mut m = locked(m);
                    m.PF_RATIO_THIS_BARCODE_TO_BEST_BARCODE_PCT = m.PF_PCT_MATCHES / best;
                }
            }
        }
        if assigned > 0 {
            let mean = assigned as f64 / metrics.len() as f64;
            for (_, m) in metrics {
                let mut m = locked(m);
                m.PF_NORMALIZED_MATCHES = m.PF_READS as f64 / mean;
            }
        }
    }

    pub fn parseInputFile(
        input: &str,
        structure: &ReadStructure,
    ) -> NativeResult<(BarcodeMetrics, Vec<String>)> {
        let mut messages = Vec::new();
        let mut metrics = Vec::new();
        let p = TabbedTextFileWithHeaderParser::file(input)?;
        let labels = p.columnLabelsList();
        let mut columns = Vec::new();
        for name in labels.iter() {
            let name = name.as_ref().ok_or_else(|| {
                exceptions::error(
                    "java.lang.NullPointerException",
                    r#"Cannot invoke "String.toUpperCase()" because "name" is null"#,
                )
            })?;
            if !name.eq_ignore_ascii_case(BARCODE_NAME_COLUMN)
                && BARCODE_PREFIXES
                    .iter()
                    .any(|prefix| name.to_uppercase().starts_with(&prefix.to_uppercase()))
            {
                columns.push(name.as_str());
            }
        }
        let count = structure.sample_barcodes.length();
        if count as usize != columns.len() {
            messages.push(format!(
                "Expected {count} valid barcode columns, but found {}",
                columns.join(",")
            ));
        }
        columns.sort_by(|a, b| {
            a.encode_utf16()
                .count()
                .cmp(&b.encode_utf16().count())
                .then_with(|| a.encode_utf16().cmp(b.encode_utf16()))
        });
        let first = columns.first().ok_or_else(|| {
            exceptions::error(
                "java.lang.IndexOutOfBoundsException",
                "Index 0 out of bounds for length 0",
            )
        })?;
        let numbered = first.rsplit_once('_').filter(|(base, n)| {
            n.len() == 1
                && n.as_bytes()[0].is_ascii_digit()
                && !base.contains(['\r', '\n', '\u{85}', '\u{2028}', '\u{2029}'])
        });
        let has_name = p.hasColumn(BARCODE_NAME_COLUMN);
        let has_lib = p.hasColumn(LIBRARY_NAME_COLUMN);
        let mut seen = HashSet::new();
        let iter = p.iterator()?;
        while iter.hasNext()? {
            let fields = iter.next()?;
            let mut parts = Vec::new();
            for d in structure.descriptors().iter().flatten() {
                if d.read_type != Some(ReadType::Barcode) {
                    continue;
                }
                let col = numbered.map_or_else(
                    || first.to_string(),
                    |(base, _)| format!("{base}_{}", parts.len() + 1),
                );
                let field = fields.getField(col.as_str())?;
                if field.is_none() {
                    messages.push(format!(
                        "Null barcode in column {col} of row: {}",
                        fields.getCurrentLine().unwrap_or("null")
                    ));
                }
                parts.push(JStr::from(field.unwrap_or("")));
            }
            let display = joined(&parts, "-").to_string_lossy();
            let key = joined(&parts, "");
            if !key.as_units().is_empty() && key.as_units().iter().all(|x| matches!(*x, 78 | 110)) {
                continue;
            }
            if !seen.insert(display.clone()) {
                messages.push(format!(
                    "Barcode {display} specified more than once in {input}"
                ));
            }
            let name = if has_name {
                fields.getField(BARCODE_NAME_COLUMN)?
            } else {
                Some("")
            };
            let lib = if has_lib {
                fields.getField(LIBRARY_NAME_COLUMN)?
            } else {
                Some("")
            };
            put(&mut metrics, key, row(name, lib, &parts));
        }
        p.close();
        Ok((metrics, messages))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Observed with Picard.
    #[test]
    fn lanes_are_null_until_the_list_is_assigned() {
        let mut command = ExtractBarcodesProgram::default();
        assert!(command.LANE.is_none());
        let iteration = command.lanes_for_iteration().unwrap_err();
        let stream = command.lanes_for_stream().unwrap_err();
        assert_eq!(iteration.class, "java.lang.NullPointerException");
        assert_eq!(stream.class, "java.lang.NullPointerException");
        assert!(iteration.to_string().contains("List.iterator()"));
        assert!(stream.to_string().contains("List.stream()"));
        command.LANE = Some(Vec::new());
        assert!(command.lanes_for_iteration().unwrap().is_empty());
        assert!(command.lanes_for_stream().unwrap().is_empty());
        command.LANE = Some(vec![2, 1, 2]);
        assert_eq!(command.lanes_for_stream().unwrap(), [2, 1, 2]);
    }
}
