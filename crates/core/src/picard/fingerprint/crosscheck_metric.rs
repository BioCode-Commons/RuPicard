//! Port of `picard/fingerprint/CrosscheckMetric.java` (owner: T07).
// Copyright (c) 2016 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]
use crate::picard::metrics::multilevel_metrics::{MetricBean, MetricCell, metric_fields};
use ruhtsjdk::htsjdk::samtools::util::{FormatType, FormatValue};
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::{fmt, rc::Rc};

fn null(message: &str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(message.into()),
    }
}
fn enum_value<T: Copy>(
    name: Option<&JStr>,
    class: &str,
    values: &[T],
    constant: fn(T) -> &'static str,
) -> JResult<T> {
    let name = name.ok_or_else(|| null("Name is null"))?;
    if let Some(value) = values.iter().copied().find(|v| {
        constant(*v)
            .encode_utf16()
            .eq(name.as_units().iter().copied())
    }) {
        return Ok(value);
    }
    let mut units: Vec<u16> = format!("No enum constant {class}.")
        .encode_utf16()
        .collect();
    units.extend_from_slice(name.as_units());
    Err(JavaException {
        class: "java.lang.IllegalArgumentException",
        message: Some(JStr::from_units(units)),
    })
}
fn compare(ordinal: i32, other: Option<i32>) -> JResult<i32> {
    let other = other
        .ok_or_else(|| null(r#"Cannot invoke "Object.getClass()" because "<local2>" is null"#))?;
    Ok(ordinal - other)
}

/// The five named constants are the only constructible values. INCONCLUSIVE
/// has two absent Boolean fields, distinct from an absent RESULT.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub struct FingerprintResult {
    index: u8,
    expected: Option<bool>,
    matched: Option<bool>,
}
impl FingerprintResult {
    pub const EXPECTED_MATCH: Self = Self::new(Some(true), Some(true));
    pub const EXPECTED_MISMATCH: Self = Self::new(Some(true), Some(false));
    pub const UNEXPECTED_MATCH: Self = Self::new(Some(false), Some(true));
    pub const UNEXPECTED_MISMATCH: Self = Self::new(Some(false), Some(false));
    pub const INCONCLUSIVE: Self = Self::new(None, None);

    const NAMES: &'static [&'static str; 5] = &[
        "EXPECTED_MATCH",
        "EXPECTED_MISMATCH",
        "UNEXPECTED_MATCH",
        "UNEXPECTED_MISMATCH",
        "INCONCLUSIVE",
    ];
    const CLASS: &'static str = "picard.fingerprint.CrosscheckMetric.FingerprintResult";
    const fn new(expected: Option<bool>, matched: Option<bool>) -> Self {
        let index = match (expected, matched) {
            (Some(true), Some(true)) => 0,
            (Some(true), Some(false)) => 1,
            (Some(false), Some(true)) => 2,
            (Some(false), Some(false)) => 3,
            (None, None) => 4,
            _ => panic!("invalid fingerprint result declaration"),
        };
        Self {
            index,
            expected,
            matched,
        }
    }
    pub const fn isExpected(self) -> Option<bool> {
        self.expected
    }
    pub const fn isMatch(self) -> Option<bool> {
        self.matched
    }
    pub const fn values() -> [Self; 5] {
        [
            Self::EXPECTED_MATCH,
            Self::EXPECTED_MISMATCH,
            Self::UNEXPECTED_MATCH,
            Self::UNEXPECTED_MISMATCH,
            Self::INCONCLUSIVE,
        ]
    }
    pub const fn name(self) -> &'static str {
        Self::NAMES[self.index as usize]
    }
    pub const fn ordinal(self) -> i32 {
        self.index as i32
    }
    pub fn valueOf(name: Option<&JStr>) -> JResult<Self> {
        enum_value(name, Self::CLASS, &Self::values(), Self::name)
    }
    pub fn compareTo(self, other: Option<Self>) -> JResult<i32> {
        compare(self.ordinal(), other.map(Self::ordinal))
    }
}
impl fmt::Display for FingerprintResult {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}
impl MetricCell for FingerprintResult {
    const KIND: FormatType<'static> = FormatType::Enum {
        name: Self::CLASS,
        constants: Self::NAMES,
    };
    fn encode_cell(&self) -> FormatValue {
        FormatValue::Enum(self.name().into())
    }
    fn decode_cell(v: &FormatValue) -> Option<Self> {
        let FormatValue::Enum(name) = v else {
            return None;
        };
        Self::values().into_iter().find(|x| x.name() == name)
    }
}

#[allow(clippy::upper_case_acronyms)]
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub enum DataType {
    FILE,
    SAMPLE,
    LIBRARY,
    READGROUP,
}
impl DataType {
    const NAMES: &'static [&'static str; 4] = &["FILE", "SAMPLE", "LIBRARY", "READGROUP"];
    const CLASS: &'static str = "picard.fingerprint.CrosscheckMetric.DataType";
    pub const fn values() -> [Self; 4] {
        [Self::FILE, Self::SAMPLE, Self::LIBRARY, Self::READGROUP]
    }
    pub const fn name(self) -> &'static str {
        Self::NAMES[self as usize]
    }
    pub const fn ordinal(self) -> i32 {
        self as i32
    }
    pub fn valueOf(name: Option<&JStr>) -> JResult<Self> {
        enum_value(name, Self::CLASS, &Self::values(), Self::name)
    }
    pub fn compareTo(self, other: Option<Self>) -> JResult<i32> {
        compare(self.ordinal(), other.map(Self::ordinal))
    }
}
impl fmt::Display for DataType {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}
impl MetricCell for DataType {
    const KIND: FormatType<'static> = FormatType::Enum {
        name: Self::CLASS,
        constants: Self::NAMES,
    };
    fn encode_cell(&self) -> FormatValue {
        FormatValue::Enum(self.name().into())
    }
    fn decode_cell(v: &FormatValue) -> Option<Self> {
        let FormatValue::Enum(name) = v else {
            return None;
        };
        Self::values().into_iter().find(|x| x.name() == name)
    }
}

// Reading typed cells creates fresh values. In-memory copies share handles
// and retain the original UTF-16 units and binary64 bits.
impl MetricCell for Rc<JStr> {
    const KIND: FormatType<'static> = <JStr as MetricCell>::KIND;
    fn encode_cell(&self) -> FormatValue {
        self.as_ref().encode_cell()
    }
    fn decode_cell(value: &FormatValue) -> Option<Self> {
        <JStr as MetricCell>::decode_cell(value).map(Rc::new)
    }
}
impl MetricCell for Rc<i32> {
    const KIND: FormatType<'static> = <i32 as MetricCell>::KIND;
    fn encode_cell(&self) -> FormatValue {
        self.as_ref().encode_cell()
    }
    fn decode_cell(value: &FormatValue) -> Option<Self> {
        <i32 as MetricCell>::decode_cell(value).map(Rc::new)
    }
}
impl MetricCell for Rc<f64> {
    const KIND: FormatType<'static> = <f64 as MetricCell>::KIND;
    fn encode_cell(&self) -> FormatValue {
        self.as_ref().encode_cell()
    }
    fn decode_cell(value: &FormatValue) -> Option<Self> {
        <f64 as MetricCell>::decode_cell(value).map(Rc::new)
    }
}

#[derive(Clone, Debug, Default)]
pub struct CrosscheckMetric {
    pub LEFT_GROUP_VALUE: Option<Rc<JStr>>,
    pub RIGHT_GROUP_VALUE: Option<Rc<JStr>>,
    pub RESULT: Option<FingerprintResult>,
    pub DATA_TYPE: Option<DataType>,
    pub LOD_SCORE: Option<Rc<f64>>,
    pub LOD_SCORE_TUMOR_NORMAL: Option<Rc<f64>>,
    pub LOD_SCORE_NORMAL_TUMOR: Option<Rc<f64>>,
    pub LEFT_RUN_BARCODE: Option<Rc<JStr>>,
    pub LEFT_LANE: Option<Rc<i32>>,
    pub LEFT_MOLECULAR_BARCODE_SEQUENCE: Option<Rc<JStr>>,
    pub LEFT_LIBRARY: Option<Rc<JStr>>,
    pub LEFT_SAMPLE: Option<Rc<JStr>>,
    pub LEFT_FILE: Option<Rc<JStr>>,
    pub RIGHT_RUN_BARCODE: Option<Rc<JStr>>,
    pub RIGHT_LANE: Option<Rc<i32>>,
    pub RIGHT_MOLECULAR_BARCODE_SEQUENCE: Option<Rc<JStr>>,
    pub RIGHT_LIBRARY: Option<Rc<JStr>>,
    pub RIGHT_SAMPLE: Option<Rc<JStr>>,
    pub RIGHT_FILE: Option<Rc<JStr>>,
}
impl CrosscheckMetric {
    pub fn new() -> Self {
        Self::default()
    }
}
impl MetricBean for CrosscheckMetric {
    const CLASS: &'static str = "picard.fingerprint.CrosscheckMetric";
    metric_fields!(
        LEFT_GROUP_VALUE,
        RIGHT_GROUP_VALUE,
        RESULT,
        DATA_TYPE,
        LOD_SCORE,
        LOD_SCORE_TUMOR_NORMAL,
        LOD_SCORE_NORMAL_TUMOR,
        LEFT_RUN_BARCODE,
        LEFT_LANE,
        LEFT_MOLECULAR_BARCODE_SEQUENCE,
        LEFT_LIBRARY,
        LEFT_SAMPLE,
        LEFT_FILE,
        RIGHT_RUN_BARCODE,
        RIGHT_LANE,
        RIGHT_MOLECULAR_BARCODE_SEQUENCE,
        RIGHT_LIBRARY,
        RIGHT_SAMPLE,
        RIGHT_FILE,
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn enum_truth_table_and_order() {
        let results = FingerprintResult::values();
        for (i, (expected, matched)) in [
            (Some(true), Some(true)),
            (Some(true), Some(false)),
            (Some(false), Some(true)),
            (Some(false), Some(false)),
            (None, None),
        ]
        .into_iter()
        .enumerate()
        {
            let r = results[i];
            assert_eq!(r.isExpected(), expected);
            assert_eq!(r.isMatch(), matched);
            assert_eq!(r.ordinal(), i as i32);
            assert_eq!(
                FingerprintResult::valueOf(Some(&JStr::from(r.name()))).unwrap(),
                r
            );
            for v in results {
                assert_eq!(r.compareTo(Some(v)).unwrap(), i as i32 - v.ordinal());
            }
        }
        for (i, v) in DataType::values().into_iter().enumerate() {
            assert_eq!(v.ordinal(), i as i32);
            assert_eq!(DataType::valueOf(Some(&JStr::from(v.name()))).unwrap(), v);
        }
    }

    #[test]
    fn invalid_names_preserve_utf16_and_null_failures() {
        let s = JStr::from_units(vec![0xd800, 0, 0xdc00]);
        let failure = FingerprintResult::valueOf(Some(&s)).unwrap_err();
        assert_eq!(failure.class, "java.lang.IllegalArgumentException");
        assert!(failure.message.unwrap().as_units().ends_with(s.as_units()));
        assert_eq!(
            DataType::valueOf(None).unwrap_err().message,
            Some("Name is null".into())
        );
        assert_eq!(
            FingerprintResult::INCONCLUSIVE
                .compareTo(None)
                .unwrap_err()
                .class,
            "java.lang.NullPointerException"
        );
    }

    #[test]
    fn typed_round_trip_does_not_canonicalize_doubles_or_nulls() {
        let row = CrosscheckMetric {
            RESULT: Some(FingerprintResult::INCONCLUSIVE),
            DATA_TYPE: Some(DataType::LIBRARY),
            LOD_SCORE: Some(Rc::new(f64::from_bits(0x7ff800000000003b))),
            LOD_SCORE_TUMOR_NORMAL: Some(Rc::new(-0.0)),
            LEFT_GROUP_VALUE: Some(Rc::new(JStr::from("é"))),
            LEFT_LANE: Some(Rc::new(i32::MIN)),
            ..CrosscheckMetric::new()
        };
        let copy = CrosscheckMetric::from_metric_base(&row.to_metric_base()).unwrap();
        assert_eq!(copy.LOD_SCORE.unwrap().to_bits(), 0x7ff800000000003b);
        assert_eq!(copy.LOD_SCORE_TUMOR_NORMAL.unwrap().to_bits(), 1 << 63);
        assert_eq!(copy.LEFT_LANE.as_deref(), Some(&i32::MIN));
        assert_eq!(copy.LEFT_GROUP_VALUE, row.LEFT_GROUP_VALUE);
        assert_eq!(copy.RESULT, row.RESULT);
        assert_eq!(copy.DATA_TYPE, row.DATA_TYPE);
        assert!(copy.LOD_SCORE_NORMAL_TUMOR.is_none());
        assert!(copy.RIGHT_LANE.is_none());
        assert_eq!(CrosscheckMetric::FIELD_NAMES.len(), 19);
    }
}
