//! Port of `picard/illumina/BarcodeMetric.java` (owner: T33C).
#![allow(non_snake_case)]

use crate::helpers::strings::encoded;
use crate::picard::metrics::multilevel_metrics::MetricCell;
use crate::picard::metrics::multilevel_metrics::{MetricBean, metric_fields};
use ruhtsjdk::htsjdk::samtools::util::{FormatType, FormatValue};
use rupicard_jdk::java::lang::j_str::JStr;

impl MetricCell for JStr {
    const KIND: FormatType<'static> = FormatType::String;
    fn encode_cell(&self) -> FormatValue {
        FormatValue::String(encoded(self))
    }
    fn decode_cell(value: &FormatValue) -> Option<Self> {
        match value {
            FormatValue::String(s) => Some(Self::from(s)),
            _ => None,
        }
    }
}
use std::sync::Arc;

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
    /// The bases of each barcode read. Copies share them.
    pub barcodeBytes: Arc<[Vec<u8>]>,
}

impl BarcodeMetric {
    pub fn new(
        name: Option<&JStr>,
        library: Option<&JStr>,
        display: &JStr,
        sequences: &[JStr],
    ) -> Self {
        let bytes = |s: &JStr| s.as_units().iter().map(|&unit| unit as u8).collect();
        let without = |s: &JStr| {
            let units = s.as_units().iter().copied();
            JStr::from_units(units.filter(|&u| u != u16::from(b'-')).collect())
        };
        Self {
            BARCODE: Some(display.clone()),
            BARCODE_WITHOUT_DELIMITER: Some(without(display)),
            BARCODE_NAME: name.cloned(),
            LIBRARY_NAME: library.cloned(),
            barcodeBytes: sequences.iter().map(bytes).collect(),
            ..Self::default()
        }
    }

    /// A copy without the counts.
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

    pub fn merge(&mut self, m: &Self) {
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
            barcodeBytes: Arc::new([]),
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
        assert!(value.barcodeBytes.is_empty());
        assert_eq!(BarcodeMetric::FIELD_NAMES.len(), 15);
        assert_eq!(BarcodeMetric::FIELD_NAMES[14], "PF_NORMALIZED_MATCHES");
        assert!(!BarcodeMetric::FIELD_NAMES.contains(&"barcodeBytes"));
    }

    #[test]
    fn copy_resets_counts_and_shares_the_barcode_bytes() {
        let sequences = ["áβ中🌻", "CC"].map(JStr::from);
        let name = JStr::from("sample");
        let mut original = BarcodeMetric::new(Some(&name), None, &JStr::from("AA--CC"), &sequences);
        original.READS = 9;
        original.PF_NORMALIZED_MATCHES = 3.5;
        let copy = original.copy();
        assert_eq!(copy.BARCODE_WITHOUT_DELIMITER, Some(JStr::from("AACC")));
        assert_eq!(copy.READS, 0);
        assert_eq!(copy.PF_NORMALIZED_MATCHES, 0.);
        assert!(Arc::ptr_eq(&original.barcodeBytes, &copy.barcodeBytes));
        assert_eq!(copy.barcodeBytes[0], [225, 178, 45, 60, 59]);
    }

    #[test]
    fn preserve_utf16_except_at_the_final_writer() {
        let name = JStr::from_slice(&[0xdcab, 0x0041, 0xd800]);
        let display = JStr::from_slice(&[0xd83d, 45, 0xde00]);
        let copy =
            BarcodeMetric::new(Some(&name), None, &display, std::slice::from_ref(&name)).copy();
        assert_eq!(copy.BARCODE, Some(display));
        assert_eq!(copy.BARCODE_WITHOUT_DELIMITER, Some(JStr::from("😀")));
        assert_eq!(copy.BARCODE_NAME.as_ref(), Some(&name));
        let FormatValue::String(text) = copy.BARCODE_NAME.encode_cell() else {
            panic!("not a String")
        };
        assert_eq!(text, "?A?");
        assert_eq!(copy.barcodeBytes[0], [171, 65, 0]);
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
        a.merge(&b);
        assert_eq!(a.READS, i64::MIN);
        assert_eq!(a.PF_ONE_MISMATCH_MATCHES, 14);
        assert_eq!(a.PF_PCT_MATCHES, 0.4);
    }
}
