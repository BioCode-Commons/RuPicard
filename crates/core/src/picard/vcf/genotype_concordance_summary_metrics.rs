//! Port of `picard/vcf/GenotypeConcordanceSummaryMetrics.java` (owner: T26).
// Copyright (c) The Broad Institute. See licenses/picard-LICENSE.txt.

use super::genotype_concordance_counts::GenotypeConcordanceCounts;
use super::genotype_concordance_scheme_factory::GenotypeConcordanceSchemeFactory;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::{samtools::util::FormatValue, variant::variantcontext::VariantType};

#[derive(Debug, Clone, Default)]
#[allow(non_snake_case)]
pub struct GenotypeConcordanceSummaryMetrics {
    pub VARIANT_TYPE: Option<VariantType>,
    pub TRUTH_SAMPLE: Option<String>,
    pub CALL_SAMPLE: Option<String>,
    pub HET_SENSITIVITY: f64,
    pub HET_PPV: f64,
    pub HET_SPECIFICITY: f64,
    pub HOMVAR_SENSITIVITY: f64,
    pub HOMVAR_PPV: f64,
    pub HOMVAR_SPECIFICITY: f64,
    pub VAR_SENSITIVITY: f64,
    pub VAR_PPV: f64,
    pub VAR_SPECIFICITY: f64,
    pub GENOTYPE_CONCORDANCE: f64,
    pub NON_REF_GENOTYPE_CONCORDANCE: f64,
}

#[allow(non_snake_case)]
impl GenotypeConcordanceSummaryMetrics {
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
        Ok(Self {
            VARIANT_TYPE: Some(variant_type),
            TRUTH_SAMPLE: Some(truth.to_owned()),
            CALL_SAMPLE: Some(call.to_owned()),
            HET_SENSITIVITY: counts
                .getSensitivity(&scheme, GenotypeConcordanceCounts::HET_TRUTH_STATES)?,
            HET_PPV: counts.Ppv(&scheme, GenotypeConcordanceCounts::HET_CALL_STATES)?,
            HET_SPECIFICITY: f64::NAN,
            HOMVAR_SENSITIVITY: counts
                .getSensitivity(&scheme, GenotypeConcordanceCounts::HOM_VAR_TRUTH_STATES)?,
            HOMVAR_PPV: counts.Ppv(&scheme, GenotypeConcordanceCounts::HOM_VAR_CALL_STATES)?,
            HOMVAR_SPECIFICITY: f64::NAN,
            VAR_SENSITIVITY: counts
                .getSensitivity(&scheme, GenotypeConcordanceCounts::VAR_TRUTH_STATES)?,
            VAR_PPV: counts.Ppv(&scheme, GenotypeConcordanceCounts::VAR_CALL_STATES)?,
            VAR_SPECIFICITY: counts
                .getSpecificity(&scheme, GenotypeConcordanceCounts::VAR_TRUTH_STATES)?,
            GENOTYPE_CONCORDANCE: counts.calculateGenotypeConcordance(&scheme, missing_sites)?,
            NON_REF_GENOTYPE_CONCORDANCE: counts
                .calculateNonRefGenotypeConcordance(&scheme, missing_sites)?,
        })
    }

    pub fn columns() -> &'static [&'static str] {
        &[
            "VARIANT_TYPE",
            "TRUTH_SAMPLE",
            "CALL_SAMPLE",
            "HET_SENSITIVITY",
            "HET_PPV",
            "HET_SPECIFICITY",
            "HOMVAR_SENSITIVITY",
            "HOMVAR_PPV",
            "HOMVAR_SPECIFICITY",
            "VAR_SENSITIVITY",
            "VAR_PPV",
            "VAR_SPECIFICITY",
            "GENOTYPE_CONCORDANCE",
            "NON_REF_GENOTYPE_CONCORDANCE",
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
            FormatValue::Double(self.HET_SENSITIVITY),
            FormatValue::Double(self.HET_PPV),
            FormatValue::Double(self.HET_SPECIFICITY),
            FormatValue::Double(self.HOMVAR_SENSITIVITY),
            FormatValue::Double(self.HOMVAR_PPV),
            FormatValue::Double(self.HOMVAR_SPECIFICITY),
            FormatValue::Double(self.VAR_SENSITIVITY),
            FormatValue::Double(self.VAR_PPV),
            FormatValue::Double(self.VAR_SPECIFICITY),
            FormatValue::Double(self.GENOTYPE_CONCORDANCE),
            FormatValue::Double(self.NON_REF_GENOTYPE_CONCORDANCE),
        ]
    }
}
