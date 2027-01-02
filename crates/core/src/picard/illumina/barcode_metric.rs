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
