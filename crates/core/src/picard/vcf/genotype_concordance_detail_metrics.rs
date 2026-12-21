//! Port of `picard/vcf/GenotypeConcordanceDetailMetrics.java` (owner: T26).
// Copyright (c) The Broad Institute. See licenses/picard-LICENSE.txt.

use super::genotype_concordance_states::{CallState, TruthState};
use ruhtsjdk::htsjdk::{samtools::util::FormatValue, variant::variantcontext::VariantType};

#[derive(Debug, Clone, Default)]
#[allow(non_snake_case)]
pub struct GenotypeConcordanceDetailMetrics {
    pub VARIANT_TYPE: Option<VariantType>,
    pub TRUTH_SAMPLE: Option<String>,
    pub CALL_SAMPLE: Option<String>,
    pub TRUTH_STATE: Option<TruthState>,
    pub CALL_STATE: Option<CallState>,
    pub COUNT: i64,
    pub CONTINGENCY_VALUES: Option<String>,
}

#[allow(non_snake_case)]
impl GenotypeConcordanceDetailMetrics {
    pub fn new(
        variant_type: VariantType,
        truth: &str,
        call: &str,
        truth_state: TruthState,
        call_state: CallState,
        count: i64,
        contingency_values: String,
    ) -> Self {
        Self {
            VARIANT_TYPE: Some(variant_type),
            TRUTH_SAMPLE: Some(truth.to_owned()),
            CALL_SAMPLE: Some(call.to_owned()),
            TRUTH_STATE: Some(truth_state),
            CALL_STATE: Some(call_state),
            COUNT: count,
            CONTINGENCY_VALUES: Some(contingency_values),
        }
    }

    pub fn columns() -> &'static [&'static str] {
        &[
            "VARIANT_TYPE",
            "TRUTH_SAMPLE",
            "CALL_SAMPLE",
            "TRUTH_STATE",
            "CALL_STATE",
            "COUNT",
            "CONTINGENCY_VALUES",
        ]
    }

    pub fn values(&self) -> Vec<FormatValue> {
        vec![
            self.VARIANT_TYPE.map_or(FormatValue::Null, |v| {
                FormatValue::Enum(v.name().to_owned())
            }),
            self.TRUTH_SAMPLE
                .clone()
                .map_or(FormatValue::Null, FormatValue::String),
            self.CALL_SAMPLE
                .clone()
                .map_or(FormatValue::Null, FormatValue::String),
            self.TRUTH_STATE.map_or(FormatValue::Null, |v| {
                FormatValue::Enum(v.name().to_owned())
            }),
            self.CALL_STATE.map_or(FormatValue::Null, |v| {
                FormatValue::Enum(v.name().to_owned())
            }),
            FormatValue::Long(self.COUNT),
            self.CONTINGENCY_VALUES
                .clone()
                .map_or(FormatValue::Null, FormatValue::String),
        ]
    }
}
