//! Port of `picard/analysis/FingerprintingSummaryMetrics.java` (owner: U-FP).

use crate::picard::metrics::multilevel_metrics::{MetricBean, metric_fields};

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct FingerprintingSummaryMetrics {
    pub READ_GROUP: Option<String>,
    pub SAMPLE: Option<String>,
    pub LL_EXPECTED_SAMPLE: f64,
    pub LL_RANDOM_SAMPLE: f64,
    pub LOD_EXPECTED_SAMPLE: f64,
    pub HAPLOTYPES_WITH_GENOTYPES: i32,
    pub HAPLOTYPES_CONFIDENTLY_CHECKED: i32,
    pub HAPLOTYPES_CONFIDENTLY_MATCHING: i32,
    pub HET_AS_HOM: i32,
    pub HOM_AS_HET: i32,
    pub HOM_AS_OTHER_HOM: i32,
}

impl FingerprintingSummaryMetrics {
    pub fn new() -> Self {
        Self::default()
    }
}

impl MetricBean for FingerprintingSummaryMetrics {
    const CLASS: &'static str = "picard.analysis.FingerprintingSummaryMetrics";
    metric_fields!(
        READ_GROUP,
        SAMPLE,
        LL_EXPECTED_SAMPLE,
        LL_RANDOM_SAMPLE,
        LOD_EXPECTED_SAMPLE,
        HAPLOTYPES_WITH_GENOTYPES,
        HAPLOTYPES_CONFIDENTLY_CHECKED,
        HAPLOTYPES_CONFIDENTLY_MATCHING,
        HET_AS_HOM,
        HOM_AS_HET,
        HOM_AS_OTHER_HOM,
    );
}
