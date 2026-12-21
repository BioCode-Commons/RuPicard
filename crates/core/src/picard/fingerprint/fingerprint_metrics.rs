//! Port of `picard/fingerprint/FingerprintMetrics.java` (owner: U-FP).
// Copyright (c) 2019 The Broad Institute. See licenses/picard-LICENSE.txt.

use crate::picard::metrics::multilevel_metrics::{MetricBean, metric_fields};

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct FingerprintMetrics {
    pub SAMPLE_ALIAS: Option<String>,
    pub SOURCE: Option<String>,
    pub INFO: Option<String>,
    pub HAPLOTYPES: i64,
    pub HAPLOTYPES_WITH_EVIDENCE: i64,
    pub DEFINITE_GENOTYPES: i64,
    pub NUM_HOM_ALLELE1: i64,
    pub NUM_HOM_ALLELE2: i64,
    pub NUM_HOM_ANY: i64,
    pub NUM_HET: i64,
    pub EXPECTED_HOM_ALLELE1: f64,
    pub EXPECTED_HOM_ALLELE2: f64,
    pub EXPECTED_HET: f64,
    pub CHI_SQUARED_PVALUE: f64,
    pub LOG10_CHI_SQUARED_PVALUE: f64,
    pub CROSS_ENTROPY_LOD: f64,
    pub HET_CHI_SQUARED_PVALUE: f64,
    pub LOG10_HET_CHI_SQUARED_PVALUE: f64,
    pub HET_CROSS_ENTROPY_LOD: f64,
    pub HOM_CHI_SQUARED_PVALUE: f64,
    pub LOG10_HOM_CHI_SQUARED_PVALUE: f64,
    pub HOM_CROSS_ENTROPY_LOD: f64,
    pub LOD_SELF_CHECK: f64,
    pub DISCRIMINATORY_POWER: f64,
}

impl FingerprintMetrics {
    pub fn new() -> Self {
        Self::default()
    }
}

impl MetricBean for FingerprintMetrics {
    const CLASS: &'static str = "picard.fingerprint.FingerprintMetrics";
    metric_fields!(
        SAMPLE_ALIAS,
        SOURCE,
        INFO,
        HAPLOTYPES,
        HAPLOTYPES_WITH_EVIDENCE,
        DEFINITE_GENOTYPES,
        NUM_HOM_ALLELE1,
        NUM_HOM_ALLELE2,
        NUM_HOM_ANY,
        NUM_HET,
        EXPECTED_HOM_ALLELE1,
        EXPECTED_HOM_ALLELE2,
        EXPECTED_HET,
        CHI_SQUARED_PVALUE,
        LOG10_CHI_SQUARED_PVALUE,
        CROSS_ENTROPY_LOD,
        HET_CHI_SQUARED_PVALUE,
        LOG10_HET_CHI_SQUARED_PVALUE,
        HET_CROSS_ENTROPY_LOD,
        HOM_CHI_SQUARED_PVALUE,
        LOG10_HOM_CHI_SQUARED_PVALUE,
        HOM_CROSS_ENTROPY_LOD,
        LOD_SELF_CHECK,
        DISCRIMINATORY_POWER,
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nullable_text_and_numeric_primitives_are_distinct() {
        let row = FingerprintMetrics {
            SOURCE: Some(String::new()),
            HAPLOTYPES: i64::MAX,
            ..FingerprintMetrics::new()
        };
        let read = FingerprintMetrics::from_metric_base(&row.to_metric_base()).unwrap();
        assert_eq!(read.SAMPLE_ALIAS, None);
        assert_eq!(read.SOURCE.as_deref(), Some(""));
        assert_eq!(read.HAPLOTYPES, i64::MAX);
        assert_eq!(read.NUM_HET, 0);
        assert_eq!(read.CHI_SQUARED_PVALUE.to_bits(), 0);
    }
}
