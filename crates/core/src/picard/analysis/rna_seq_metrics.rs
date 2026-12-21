//! Port of `picard/analysis/RnaSeqMetrics.java` (owner: T29).

use crate::picard::metrics::multilevel_metrics::{MetricBean, MultilevelMetrics, metric_fields};

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct RnaSeqMetrics {
    pub PF_BASES: i64,
    pub PF_ALIGNED_BASES: i64,
    pub RIBOSOMAL_BASES: Option<i64>,
    pub CODING_BASES: i64,
    pub UTR_BASES: i64,
    pub INTRONIC_BASES: i64,
    pub INTERGENIC_BASES: i64,
    pub IGNORED_READS: i64,
    pub CORRECT_STRAND_READS: i64,
    pub INCORRECT_STRAND_READS: i64,
    pub NUM_R1_TRANSCRIPT_STRAND_READS: i64,
    pub NUM_R2_TRANSCRIPT_STRAND_READS: i64,
    pub NUM_UNEXPLAINED_READS: i64,
    pub PCT_R1_TRANSCRIPT_STRAND_READS: f64,
    pub PCT_R2_TRANSCRIPT_STRAND_READS: f64,
    pub PCT_RIBOSOMAL_BASES: Option<f64>,
    pub PCT_CODING_BASES: f64,
    pub PCT_UTR_BASES: f64,
    pub PCT_INTRONIC_BASES: f64,
    pub PCT_INTERGENIC_BASES: f64,
    pub PCT_MRNA_BASES: f64,
    pub PCT_USABLE_BASES: f64,
    pub PCT_CORRECT_STRAND_READS: f64,
    pub MEDIAN_CV_COVERAGE: f64,
    pub MEDIAN_5PRIME_BIAS: f64,
    pub MEDIAN_3PRIME_BIAS: f64,
    pub MEDIAN_5PRIME_TO_3PRIME_BIAS: f64,
    pub multilevel: MultilevelMetrics,
}

impl RnaSeqMetrics {
    pub fn new() -> Self {
        Self::default()
    }
}

impl std::ops::Deref for RnaSeqMetrics {
    type Target = MultilevelMetrics;
    fn deref(&self) -> &Self::Target {
        &self.multilevel
    }
}

impl std::ops::DerefMut for RnaSeqMetrics {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.multilevel
    }
}

impl MetricBean for RnaSeqMetrics {
    const CLASS: &'static str = "picard.analysis.RnaSeqMetrics";
    metric_fields!(
        PF_BASES,
        PF_ALIGNED_BASES,
        RIBOSOMAL_BASES,
        CODING_BASES,
        UTR_BASES,
        INTRONIC_BASES,
        INTERGENIC_BASES,
        IGNORED_READS,
        CORRECT_STRAND_READS,
        INCORRECT_STRAND_READS,
        NUM_R1_TRANSCRIPT_STRAND_READS,
        NUM_R2_TRANSCRIPT_STRAND_READS,
        NUM_UNEXPLAINED_READS,
        PCT_R1_TRANSCRIPT_STRAND_READS,
        PCT_R2_TRANSCRIPT_STRAND_READS,
        PCT_RIBOSOMAL_BASES,
        PCT_CODING_BASES,
        PCT_UTR_BASES,
        PCT_INTRONIC_BASES,
        PCT_INTERGENIC_BASES,
        PCT_MRNA_BASES,
        PCT_USABLE_BASES,
        PCT_CORRECT_STRAND_READS,
        MEDIAN_CV_COVERAGE,
        MEDIAN_5PRIME_BIAS,
        MEDIAN_3PRIME_BIAS,
        MEDIAN_5PRIME_TO_3PRIME_BIAS,
        SAMPLE,
        LIBRARY,
        READ_GROUP,
    );
}
