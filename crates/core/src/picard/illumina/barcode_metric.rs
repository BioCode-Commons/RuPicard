//! Port of `picard/illumina/BarcodeMetric.java` (owner: T33C).
#![allow(non_snake_case)]

use crate::picard::metrics::multilevel_metrics::MetricCell;
use crate::picard::{
    metrics::multilevel_metrics::{MetricBean, metric_fields},
    util::barcode_edit_distance_query::SharedRows,
};
use ruhtsjdk::htsjdk::samtools::util::{FormatType, FormatValue};
use rupicard_jdk::java::lang::j_str::JStr;

// The bean preserves all input code units. The final UTF-8 writer uses
// '?' for an unpaired surrogate, as java.io.OutputStreamWriter does.
impl MetricCell for JStr {
    const KIND: FormatType<'static> = FormatType::String;
    fn encode_cell(&self) -> FormatValue {
        let text = char::decode_utf16(self.as_units().iter().copied())
            .map(|c| c.unwrap_or('?'))
            .collect();
        FormatValue::String(text)
    }
    fn decode_cell(value: &FormatValue) -> Option<Self> {
        match value {
            FormatValue::String(s) => Some(Self::from(s)),
            _ => None,
        }
    }
}
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{cell::RefCell, rc::Rc};

#[derive(Debug, Clone)]
pub struct BarcodeMetric {
    pub BARCODE: Option<JStr>,
    pub BARCODE_WITHOUT_DELIMITER: Option<JStr>,
    pub BARCODE_NAME: Option<JStr>,
    pub LIBRARY_NAME: Option<JStr>,
    pub READS: i64,
    pub PF_READS: i64,
    pub PERFECT_MATCHES: i64,
    pub PF_PERFECT_MATCHES: i64,
    pub ONE_MISMATCH_MATCHES: i64,
    pub PF_ONE_MISMATCH_MATCHES: i64,
    pub PCT_MATCHES: f64,
    pub RATIO_THIS_BARCODE_TO_BEST_BARCODE_PCT: f64,
    pub PF_PCT_MATCHES: f64,
    pub PF_RATIO_THIS_BARCODE_TO_BEST_BARCODE_PCT: f64,
    pub PF_NORMALIZED_MATCHES: f64,
    pub barcodeBytes: Option<SharedRows>,
}

fn null(message: &str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(message.into()),
    }
}

impl BarcodeMetric {
    pub fn new(
        name: Option<&str>,
        library: Option<&str>,
        display: Option<&str>,
        sequences: Option<&[Option<&str>]>,
    ) -> JResult<Self> {
        let seqs = sequences.map(|s| s.iter().map(|v| v.map(JStr::from)).collect::<Vec<_>>());
        let borrowed = seqs
            .as_ref()
            .map(|s| s.iter().map(Option::as_ref).collect::<Vec<_>>());
        Self::new_utf16(
            name.map(JStr::from).as_ref(),
            library.map(JStr::from).as_ref(),
            display.map(JStr::from).as_ref(),
            borrowed.as_deref(),
        )
    }

    /// Constructor with the Java String domain, including lone surrogates.
    pub fn new_utf16(
        name: Option<&JStr>,
        library: Option<&JStr>,
        display: Option<&JStr>,
        sequences: Option<&[Option<&JStr>]>,
    ) -> JResult<Self> {
        let display=display.ok_or_else(||null(r#"Cannot invoke "String.replaceAll(String, String)" because "barcodeDisplay" is null"#))?;
        let rows = sequences
            .ok_or_else(|| null(r#"Cannot read the array length because "barcodeSeqs" is null"#))?
            .iter()
            .map(|s| {
                s.map(|value| {
                    crate::picard::illumina::parser::read_data::SharedBytes::new(
                        value.as_units().iter().map(|&unit| unit as u8).collect(),
                    )
                })
            })
            .collect();
        Ok(Self {
            BARCODE: Some(display.clone()),
            BARCODE_WITHOUT_DELIMITER: Some(JStr::from_units(
                display
                    .as_units()
                    .iter()
                    .copied()
                    .filter(|&u| u != u16::from(b'-'))
                    .collect(),
            )),
            BARCODE_NAME: name.cloned(),
            LIBRARY_NAME: library.cloned(),
            barcodeBytes: Some(Rc::new(RefCell::new(rows))),
            ..Self::default()
        })
    }

    /// The copy retains the outer array, including subsequent row replacements.
    pub fn copy(&self) -> Self {
        Self {
            BARCODE: self.BARCODE.clone(),
            BARCODE_WITHOUT_DELIMITER: self.BARCODE_WITHOUT_DELIMITER.clone(),
            BARCODE_NAME: self.BARCODE_NAME.clone(),
            LIBRARY_NAME: self.LIBRARY_NAME.clone(),
            barcodeBytes: self.barcodeBytes.clone(),
            ..Self::default()
        }
    }

    pub fn merge(&mut self, metric: Option<&Self>) -> JResult<()> {
        let m =
            metric.ok_or_else(|| null(r#"Cannot read field "READS" because "metric" is null"#))?;
        self.READS = self.READS.wrapping_add(m.READS);
        self.PF_READS = self.PF_READS.wrapping_add(m.PF_READS);
        self.PERFECT_MATCHES = self.PERFECT_MATCHES.wrapping_add(m.PERFECT_MATCHES);
        self.PF_PERFECT_MATCHES = self.PF_PERFECT_MATCHES.wrapping_add(m.PF_PERFECT_MATCHES);
        self.ONE_MISMATCH_MATCHES = self
            .ONE_MISMATCH_MATCHES
            .wrapping_add(m.ONE_MISMATCH_MATCHES);
        self.PF_ONE_MISMATCH_MATCHES = self
            .PF_ONE_MISMATCH_MATCHES
            .wrapping_add(m.PF_ONE_MISMATCH_MATCHES);
        Ok(())
    }

    /// Java also permits receiver and argument to refer to the same metric.
    pub fn merge_self(&mut self) {
        let snapshot = self.clone();
        self.merge(Some(&snapshot)).expect("non-null receiver");
    }
}

impl Default for BarcodeMetric {
    fn default() -> Self {
        Self {
            BARCODE: None,
            BARCODE_WITHOUT_DELIMITER: None,
            BARCODE_NAME: Some(JStr::new()),
            LIBRARY_NAME: Some(JStr::new()),
            READS: 0,
            PF_READS: 0,
            PERFECT_MATCHES: 0,
            PF_PERFECT_MATCHES: 0,
            ONE_MISMATCH_MATCHES: 0,
            PF_ONE_MISMATCH_MATCHES: 0,
            PCT_MATCHES: 0.,
            RATIO_THIS_BARCODE_TO_BEST_BARCODE_PCT: 0.,
            PF_PCT_MATCHES: 0.,
            PF_RATIO_THIS_BARCODE_TO_BEST_BARCODE_PCT: 0.,
            PF_NORMALIZED_MATCHES: 0.,
            barcodeBytes: None,
        }
    }
}

impl MetricBean for BarcodeMetric {
    const CLASS: &'static str = "picard.illumina.BarcodeMetric";
    metric_fields!(
        BARCODE,
        BARCODE_WITHOUT_DELIMITER,
        BARCODE_NAME,
        LIBRARY_NAME,
        READS,
        PF_READS,
        PERFECT_MATCHES,
        PF_PERFECT_MATCHES,
        ONE_MISMATCH_MATCHES,
        PF_ONE_MISMATCH_MATCHES,
        PCT_MATCHES,
        RATIO_THIS_BARCODE_TO_BEST_BARCODE_PCT,
        PF_PCT_MATCHES,
        PF_RATIO_THIS_BARCODE_TO_BEST_BARCODE_PCT,
        PF_NORMALIZED_MATCHES
    );
}

// Existing command adapter retained until the command is ported.
use crate::helpers::{hts_illumina::text, hts_metrics2::Report};
use rupicard_boundary::value::Value;

#[derive(Default)]
pub(super) struct Metric {
    pub sequence: String,
    pub name: String,
    pub library: String,
    // read count, perfect matches and single mismatches, total and PF
    pub counts: [i64; 6],
}

impl Metric {
    pub fn count(&mut self, pf: bool, distance: Option<usize>) {
        self.counts[0] += 1;
        self.counts[1] += i64::from(pf);
        if let Some(d @ 0..=1) = distance {
            self.counts[2 + 2 * d] += 1;
            self.counts[3 + 2 * d] += i64::from(pf);
        }
    }
}

pub(super) const COLUMNS: &str = concat!(
    "BARCODE\tBARCODE_WITHOUT_DELIMITER\tBARCODE_NAME\tLIBRARY_NAME\tREADS\tPF_READS\t",
    "PERFECT_MATCHES\tPF_PERFECT_MATCHES\tONE_MISMATCH_MATCHES\tPF_ONE_MISMATCH_MATCHES\t",
    "PCT_MATCHES\tRATIO_THIS_BARCODE_TO_BEST_BARCODE_PCT\tPF_PCT_MATCHES\t",
    "PF_RATIO_THIS_BARCODE_TO_BEST_BARCODE_PCT\tPF_NORMALIZED_MATCHES"
);

fn ratio(n: f64, d: f64) -> f64 {
    if d > 0.0 { n / d } else { 0.0 }
}

// ExtractBarcodesProgram.finalizeMetrics. The last row is unassigned.
// Use the ratio of percentages (two divisions before the final divide).
pub(super) fn report(metrics: &[Metric], dual: bool) -> Report {
    let assigned = &metrics[..metrics.len() - 1];
    let mean = assigned.iter().map(|m| m.counts[1]).sum::<i64>() as f64 / assigned.len() as f64;
    let total = [0, 1].map(|i: usize| metrics.iter().map(|m| m.counts[i]).sum::<i64>() as f64);
    let best = [0, 1].map(|i: usize| {
        ratio(
            assigned.iter().map(|m| m.counts[i]).max().unwrap_or(0) as f64,
            total[i],
        )
    });
    let mut report = Report::default();
    for (index, m) in metrics.iter().enumerate() {
        let mut display = m.sequence.clone();
        if dual {
            display.insert(8, '-');
        }
        let mut row = vec![
            text(&display),
            text(&m.sequence),
            text(&m.name),
            text(&m.library),
        ];
        row.extend(m.counts.map(Value::Long));
        for i in 0..2 {
            let fraction = ratio(m.counts[i] as f64, total[i]);
            row.extend([
                Value::double(fraction),
                Value::double(ratio(fraction, best[i])),
            ]);
        }
        row.push(Value::double(if index < assigned.len() {
            ratio(m.counts[1] as f64, mean)
        } else {
            0.0
        }));
        report.rows.push(row);
    }
    report
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_metric_has_null_barcode_and_annotated_public_columns() {
        let value = BarcodeMetric::default();
        assert_eq!(value.BARCODE, None);
        assert_eq!(value.BARCODE_NAME, Some(JStr::new()));
        assert_eq!(value.LIBRARY_NAME, Some(JStr::new()));
        assert!(value.barcodeBytes.is_none());
        assert_eq!(BarcodeMetric::FIELD_NAMES.len(), 15);
        assert_eq!(BarcodeMetric::FIELD_NAMES[14], "PF_NORMALIZED_MATCHES");
        assert!(!BarcodeMetric::FIELD_NAMES.contains(&"barcodeBytes"));
    }

    #[test]
    fn copy_resets_derived_fields_and_shares_the_outer_table() {
        let mut original = BarcodeMetric::new(
            Some("sample"),
            None,
            Some("AA--CC"),
            Some(&[Some("áβ中🌻"), None]),
        )
        .unwrap();
        original.READS = 9;
        original.PF_NORMALIZED_MATCHES = 3.5;
        let copy = original.copy();
        assert_eq!(copy.BARCODE_WITHOUT_DELIMITER, Some(JStr::from("AACC")));
        assert_eq!(copy.READS, 0);
        assert_eq!(copy.PF_NORMALIZED_MATCHES, 0.);
        let rows = original.barcodeBytes.as_ref().unwrap();
        assert!(Rc::ptr_eq(rows, copy.barcodeBytes.as_ref().unwrap()));
        assert_eq!(
            rows.borrow()[0].as_ref().unwrap().borrow(),
            &[225, 178, 45, 60, 59]
        );
        assert!(rows.borrow()[1].is_none());
        rows.borrow_mut()[0] = None;
        assert!(copy.barcodeBytes.unwrap().borrow()[0].is_none());
    }

    #[test]
    fn preserve_utf16_except_at_the_final_writer() {
        let name = JStr::from_slice(&[0xdcab, 0x0041, 0xd800]);
        let display = JStr::from_slice(&[0xd83d, 45, 0xde00]);
        let original =
            BarcodeMetric::new_utf16(Some(&name), None, Some(&display), Some(&[Some(&name)]))
                .unwrap();
        let copy = original.copy();
        assert_eq!(copy.BARCODE, Some(display));
        assert_eq!(copy.BARCODE_WITHOUT_DELIMITER, Some(JStr::from("😀")));
        assert_eq!(copy.BARCODE_NAME.as_ref(), Some(&name));
        let FormatValue::String(text) = copy.BARCODE_NAME.encode_cell() else {
            panic!("not a String")
        };
        assert_eq!(text, "?A?");
        assert_eq!(
            copy.barcodeBytes.unwrap().borrow()[0]
                .as_ref()
                .unwrap()
                .borrow(),
            &[171, 65, 0]
        );
    }

    #[test]
    fn merge_wraps_and_preserves_calculated_fields() {
        let mut a = BarcodeMetric {
            READS: i64::MAX,
            PF_ONE_MISMATCH_MATCHES: 6,
            PF_PCT_MATCHES: 0.4,
            ..BarcodeMetric::default()
        };
        let b = BarcodeMetric {
            READS: 1,
            PF_ONE_MISMATCH_MATCHES: 8,
            PF_PCT_MATCHES: 0.3,
            ..BarcodeMetric::default()
        };
        a.merge(Some(&b)).unwrap();
        assert_eq!(a.READS, i64::MIN);
        assert_eq!(a.PF_ONE_MISMATCH_MATCHES, 14);
        a.merge_self();
        assert_eq!(a.READS, 0);
        assert_eq!(a.PF_ONE_MISMATCH_MATCHES, 28);
        assert_eq!(a.PF_PCT_MATCHES, 0.4);
        assert!(a.merge(None).is_err());
    }
}
