//! Port of `picard/analysis/FingerprintingDetailMetrics.java` (owner: U-FP).

use crate::picard::metrics::multilevel_metrics::{MetricBean, metric_fields};

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct FingerprintingDetailMetrics {
    pub READ_GROUP: Option<String>,
    pub SAMPLE: Option<String>,
    pub SNP: Option<String>,
    pub SNP_ALLELES: Option<String>,
    pub CHROM: Option<String>,
    pub POSITION: i32,
    pub EXPECTED_GENOTYPE: Option<String>,
    pub OBSERVED_GENOTYPE: Option<String>,
    pub LOD: f64,
    pub OBS_A: i32,
    pub OBS_B: i32,
}

impl FingerprintingDetailMetrics {
    pub fn new() -> Self {
        Self::default()
    }
}

impl MetricBean for FingerprintingDetailMetrics {
    const CLASS: &'static str = "picard.analysis.FingerprintingDetailMetrics";
    metric_fields!(
        READ_GROUP,
        SAMPLE,
        SNP,
        SNP_ALLELES,
        CHROM,
        POSITION,
        EXPECTED_GENOTYPE,
        OBSERVED_GENOTYPE,
        LOD,
        OBS_A,
        OBS_B,
    );
}
