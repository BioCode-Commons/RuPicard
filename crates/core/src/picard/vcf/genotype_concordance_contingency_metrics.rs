//! Port of `picard/vcf/GenotypeConcordanceContingencyMetrics.java` (owner: T26).
// Copyright (c) The Broad Institute. See licenses/picard-LICENSE.txt.

use super::genotype_concordance_counts::GenotypeConcordanceCounts;
use super::genotype_concordance_scheme_factory::GenotypeConcordanceSchemeFactory;
use super::genotype_concordance_states::ContingencyState;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::{samtools::util::FormatValue, variant::variantcontext::VariantType};

#[derive(Debug, Clone, Default)]
#[allow(non_snake_case)]
pub struct GenotypeConcordanceContingencyMetrics {
    pub VARIANT_TYPE: Option<VariantType>,
    pub TRUTH_SAMPLE: Option<String>,
    pub CALL_SAMPLE: Option<String>,
    pub TP_COUNT: i64,
    pub TN_COUNT: i64,
    pub FP_COUNT: i64,
    pub FN_COUNT: i64,
    pub EMPTY_COUNT: i64,
}

#[allow(non_snake_case)]
impl GenotypeConcordanceContingencyMetrics {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn fromCounts(
        variant_type: VariantType,
        counts: &GenotypeConcordanceCounts,
        truth: &str,
        call: &str,
        missing_sites: bool,
    ) -> NativeResult<Self> {
        let scheme = GenotypeConcordanceSchemeFactory::getScheme(missing_sites);
        scheme.validateScheme()?;
        counts.validateCountsAgainstScheme(&scheme)?;
        let totals = counts.getContingencyStateCounts(&scheme)?;
        Ok(Self {
            VARIANT_TYPE: Some(variant_type),
            TRUTH_SAMPLE: Some(truth.to_owned()),
            CALL_SAMPLE: Some(call.to_owned()),
            TP_COUNT: totals[&ContingencyState::TP],
            TN_COUNT: totals[&ContingencyState::TN],
            FP_COUNT: totals[&ContingencyState::FP],
            FN_COUNT: totals[&ContingencyState::FN],
            EMPTY_COUNT: totals[&ContingencyState::EMPTY],
        })
    }

    pub fn columns() -> &'static [&'static str] {
        &[
            "VARIANT_TYPE",
            "TRUTH_SAMPLE",
            "CALL_SAMPLE",
            "TP_COUNT",
            "TN_COUNT",
            "FP_COUNT",
            "FN_COUNT",
            "EMPTY_COUNT",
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
            FormatValue::Long(self.TP_COUNT),
            FormatValue::Long(self.TN_COUNT),
            FormatValue::Long(self.FP_COUNT),
            FormatValue::Long(self.FN_COUNT),
            FormatValue::Long(self.EMPTY_COUNT),
        ]
    }
}
