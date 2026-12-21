//! Port of picard/arrays/BafRegressMetrics.java (owner T07).
// Copyright (c) 2020 The Broad Institute. See licenses/picard-LICENSE.txt.

use ruhtsjdk::htsjdk::samtools::util::FormatValue;

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct BafRegressMetrics {
    pub SAMPLE: Option<String>,
    pub ESTIMATE: f64,
    pub STDERR: f64,
    pub TVAL: f64,
    pub PVAL: f64,
    pub LOG10_PVAL: f64,
    pub CALL_RATE: f64,
    pub NHOM: i32,
}

impl BafRegressMetrics {
    pub const BEAN: &'static str = "picard.arrays.BafRegressMetrics";
    pub const COLUMNS: [&'static str; 8] = [
        "SAMPLE",
        "ESTIMATE",
        "STDERR",
        "TVAL",
        "PVAL",
        "LOG10_PVAL",
        "CALL_RATE",
        "NHOM",
    ];

    pub fn into_values(self) -> [FormatValue; 8] {
        [
            self.SAMPLE.map_or(FormatValue::Null, FormatValue::String),
            self.ESTIMATE.into(),
            self.STDERR.into(),
            self.TVAL.into(),
            self.PVAL.into(),
            self.LOG10_PVAL.into(),
            self.CALL_RATE.into(),
            self.NHOM.into(),
        ]
    }
}
