//! Port of `picard/illumina/ExtractBarcodesProgram.java` (owner: T33C).
// See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]
use super::{
    barcode_extractor::{BarcodeExtractor, MetricRef},
    barcode_metric::BarcodeMetric,
    distance_metric::DistanceMetric,
    parser::{
        read_structure::ReadStructure, read_type::ReadType,
        readers::bcl_quality_evaluation_strategy::BclQualityEvaluationStrategy,
    },
};
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    metrics::multilevel_metrics::MetricBean,
    util::{
        illumina_util::IlluminaUtil,
        tabbed_text_file_with_header_parser::{HeaderError, TabbedTextFileWithHeaderParser},
    },
};
use ruhtsjdk::htsjdk::samtools::metrics::MetricsFile;
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JavaException};
use std::{cell::RefCell, collections::HashSet, rc::Rc, sync::Arc};

pub const BARCODE_COLUMN: &str = "barcode";
pub const BARCODE_SEQUENCE_COLUMN: &str = "barcode_sequence";
pub const BARCODE_NAME_COLUMN: &str = "barcode_name";
pub const LIBRARY_NAME_COLUMN: &str = "library_name";
pub const BARCODE_PREFIXES: [&str; 2] = [BARCODE_SEQUENCE_COLUMN, BARCODE_COLUMN];
pub type BarcodeMetrics = Vec<(JStr, MetricRef)>;

pub(super) fn put(map: &mut BarcodeMetrics, key: JStr, metric: BarcodeMetric) {
    let value = Rc::new(RefCell::new(metric));
    if let Some(entry) = map.iter_mut().find(|(k, _)| *k == key) {
        entry.1 = value;
    } else {
        map.push((key, value));
    }
}

pub(super) fn row(
    name: Option<&str>,
    library: Option<&str>,
    parts: &[Option<JStr>],
) -> NativeResult<BarcodeMetric> {
    let text = IlluminaUtil::barcodeSeqsToString(Some(parts))?;
    let sequences = parts.iter().map(Option::as_ref).collect::<Vec<_>>();
    Ok(BarcodeMetric::new_utf16(
        name.map(JStr::from).as_ref(),
        library.map(JStr::from).as_ref(),
        Some(&text),
        Some(&sequences),
    )?)
}

pub(super) fn sheet_error(e: HeaderError) -> Box<dyn std::error::Error> {
    use crate::picard::util::abstract_input_parser::ParseError;
    match &e {
      HeaderError::Parser(ParseError::Open(file,detail))=>{
        // The public parser wraps IOUtil's original class as text.
        let mut message=format!("htsjdk.samtools.SAMException: {detail}");
        if !std::path::Path::new(file).exists(){message.push_str(&format!("\nCaused by: java.nio.file.NoSuchFileException: {file}"));}
        return message.into();
      }
      HeaderError::Parser(ParseError::Wide{width,index,..})=>return format!("picard.PicardException: {e}\nCaused by: java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {width}").into(),
      _=>{}
    }
    let class = match e {
        HeaderError::Parser(_) | HeaderError::PicardException(_) => "picard.PicardException",
        HeaderError::NoSuchElementException(_) => "java.util.NoSuchElementException",
        HeaderError::NullPointerException => "java.lang.NullPointerException",
        HeaderError::ArrayIndexOutOfBoundsException { .. } => {
            "java.lang.ArrayIndexOutOfBoundsException"
        }
        HeaderError::NumberFormatException(_) => "java.lang.NumberFormatException",
        HeaderError::UnsupportedOperationException => "java.lang.UnsupportedOperationException",
        HeaderError::ConcurrentModificationException => "java.util.ConcurrentModificationException",
    };
    format!("{class}: {e}").into()
}

pub struct ExtractBarcodesProgram {
    pub DISTANCE_MODE: Option<DistanceMetric>,
    pub MAX_MISMATCHES: i32,
    pub MIN_MISMATCH_DELTA: i32,
    pub MAX_NO_CALLS: i32,
    pub MINIMUM_BASE_QUALITY: i32,
    pub MINIMUM_QUALITY: i32,
    /// Java leaves the field null until argument parsing creates a list.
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
    pub(super) fn lanes_for_iteration(&self) -> Result<&[i32], JavaException> {
        self.LANE.as_deref().ok_or_else(|| JavaException {
            class: "java.lang.NullPointerException",
            message: Some(
                r#"Cannot invoke "java.util.List.iterator()" because "this.LANE" is null"#.into(),
            ),
        })
    }

    pub(super) fn lanes_for_stream(&self) -> Result<&[i32], JavaException> {
        self.LANE.as_deref().ok_or_else(|| JavaException {
            class: "java.lang.NullPointerException",
            message: Some(
                r#"Cannot invoke "java.util.List.stream()" because "this.LANE" is null"#.into(),
            ),
        })
    }

    pub fn createBarcodeExtractor(&mut self) -> NativeResult<BarcodeExtractor> {
        let structure=self.inputReadStructure.as_ref().ok_or(r#"java.lang.NullPointerException: Cannot read field "sampleBarcodes" because "this.inputReadStructure" is null"#)?;
        let parts = structure
            .descriptors()
            .iter()
            .flatten()
            .filter(|r| r.read_type == Some(ReadType::Barcode))
            .map(|r| Some(JStr::from("N".repeat(r.length as usize))))
            .collect::<Vec<_>>();
        self.noMatchMetric = Some(Rc::new(RefCell::new(row(None, None, &parts)?)));
        let values = self
            .barcodeToMetrics
            .iter()
            .map(|(_, v)| Some(v.clone()))
            .collect::<Vec<_>>();
        Ok(BarcodeExtractor::new(
            Some(&values),
            self.noMatchMetric.as_ref(),
            Some(structure),
            self.MAX_NO_CALLS,
            self.MAX_MISMATCHES,
            self.MIN_MISMATCH_DELTA,
            self.MINIMUM_BASE_QUALITY,
            self.DISTANCE_MODE,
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
            file.addMetric(metric.borrow().to_metric_base());
        }
        let no_match = self
            .noMatchMetric
            .as_ref()
            .ok_or("java.lang.NullPointerException")?;
        file.addMetric(no_match.borrow().to_metric_base());
        let path = self
            .METRICS_FILE
            .as_deref()
            .ok_or("java.lang.NullPointerException")?;
        file.writeFile(path)
            .map_err(|e| -> Box<dyn std::error::Error> {
                // MetricsFile.write(File) wraps I/O failures in SAMException.
                // Retain a more specific Java exception raised by serialization.
                if let Some(cause) = e
                    .get_ref()
                    .and_then(|c| c.downcast_ref::<ruhtsjdk::htsjdk::samtools::SAMException>())
                {
                    return Box::new(JavaException {
                        class: cause.getClassName(),
                        message: cause.getMessage().map(JStr::from),
                    });
                }
                Box::new(JavaException {
                    class: "htsjdk.samtools.SAMException",
                    message: Some(e.to_string().into()),
                })
            })?;
        Ok(())
    }

    pub fn finalizeMetrics(metrics: &[(JStr, MetricRef)], no_match: &MetricRef) {
        let mut total = no_match.borrow().READS;
        let mut total_pf = no_match.borrow().PF_READS;
        let mut assigned = 0i64;
        for (_, m) in metrics {
            let m = m.borrow();
            total = total.wrapping_add(m.READS);
            total_pf = total_pf.wrapping_add(m.PF_READS);
            assigned = assigned.wrapping_add(m.PF_READS);
        }
        if total > 0 {
            let x = no_match.borrow().READS as f64 / total as f64;
            no_match.borrow_mut().PCT_MATCHES = x;
            let mut best = 0.;
            for (_, m) in metrics {
                let mut m = m.borrow_mut();
                m.PCT_MATCHES = m.READS as f64 / total as f64;
                if m.PCT_MATCHES > best {
                    best = m.PCT_MATCHES;
                }
            }
            if best > 0. {
                no_match.borrow_mut().RATIO_THIS_BARCODE_TO_BEST_BARCODE_PCT = x / best;
                for (_, m) in metrics {
                    let mut m = m.borrow_mut();
                    m.RATIO_THIS_BARCODE_TO_BEST_BARCODE_PCT = m.PCT_MATCHES / best;
                }
            }
        }
        if total_pf > 0 {
            let x = no_match.borrow().PF_READS as f64 / total_pf as f64;
            no_match.borrow_mut().PF_PCT_MATCHES = x;
            let mut best = 0.;
            for (_, m) in metrics {
                let mut m = m.borrow_mut();
                m.PF_PCT_MATCHES = m.PF_READS as f64 / total_pf as f64;
                if m.PF_PCT_MATCHES > best {
                    best = m.PF_PCT_MATCHES;
                }
            }
            if best > 0. {
                no_match
                    .borrow_mut()
                    .PF_RATIO_THIS_BARCODE_TO_BEST_BARCODE_PCT = x / best;
                for (_, m) in metrics {
                    let mut m = m.borrow_mut();
                    m.PF_RATIO_THIS_BARCODE_TO_BEST_BARCODE_PCT = m.PF_PCT_MATCHES / best;
                }
            }
        }
        if assigned > 0 {
            let mean = assigned as f64 / metrics.len() as f64;
            for (_, m) in metrics {
                let mut m = m.borrow_mut();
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
        let p = TabbedTextFileWithHeaderParser::file(input).map_err(sheet_error)?;
        let labels = p.columnLabelsList();
        let mut columns = Vec::new();
        for name in labels.iter() {
            let name=name.as_ref().ok_or(r#"java.lang.NullPointerException: Cannot invoke "String.toUpperCase()" because "name" is null"#)?;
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
        let first = columns
            .first()
            .ok_or("java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0")?;
        let numbered = first.rsplit_once('_').filter(|(base, n)| {
            n.len() == 1
                && n.as_bytes()[0].is_ascii_digit()
                && !base.contains(['\r', '\n', '\u{85}', '\u{2028}', '\u{2029}'])
        });
        let has_name = p.hasColumn(BARCODE_NAME_COLUMN);
        let has_lib = p.hasColumn(LIBRARY_NAME_COLUMN);
        let mut seen = HashSet::new();
        let iter = p.iterator().map_err(sheet_error)?;
        while iter.hasNext().map_err(sheet_error)? {
            let fields = iter.next().map_err(sheet_error)?;
            let mut parts = Vec::new();
            for d in structure.descriptors().iter().flatten() {
                if d.read_type != Some(ReadType::Barcode) {
                    continue;
                }
                let col = numbered.map_or_else(
                    || first.to_string(),
                    |(base, _)| format!("{base}_{}", parts.len() + 1),
                );
                let field = fields.getField(col.as_str()).map_err(sheet_error)?;
                if field.is_none() {
                    messages.push(format!(
                        "Null barcode in column {col} of row: {}",
                        fields.getCurrentLine().unwrap_or("null")
                    ));
                }
                parts.push(Some(JStr::from(field.unwrap_or(""))));
            }
            let display = IlluminaUtil::barcodeSeqsToString(Some(&parts))?.to_string_lossy();
            let key = IlluminaUtil::stringSeqsToString(Some(&parts), Some(&JStr::new()))?;
            if !key.as_units().is_empty() && key.as_units().iter().all(|x| matches!(*x, 78 | 110)) {
                continue;
            }
            if !seen.insert(display.clone()) {
                messages.push(format!(
                    "Barcode {display} specified more than once in {input}"
                ));
            }
            let name = if has_name {
                fields.getField(BARCODE_NAME_COLUMN).map_err(sheet_error)?
            } else {
                Some("")
            };
            let lib = if has_lib {
                fields.getField(LIBRARY_NAME_COLUMN).map_err(sheet_error)?
            } else {
                Some("")
            };
            put(&mut metrics, key, row(name, lib, &parts)?);
        }
        p.close();
        Ok((metrics, messages))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
