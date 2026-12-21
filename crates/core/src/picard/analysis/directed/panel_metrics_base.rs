//! Port of `picard/analysis/directed/PanelMetricsBase.java` (owner: T18).

use crate::picard::metrics::multilevel_metrics::{MetricBean, MultilevelMetrics, metric_fields};

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct PanelMetricsBase {
    pub TARGET_TERRITORY: i64,
    pub GENOME_SIZE: i64,
    pub TOTAL_READS: i64,
    pub PF_READS: i64,
    pub PF_BASES: i64,
    pub PF_UNIQUE_READS: i64,
    pub PF_UQ_READS_ALIGNED: i64,
    pub PF_BASES_ALIGNED: i64,
    pub PF_UQ_BASES_ALIGNED: i64,
    pub ON_TARGET_BASES: i64,
    pub PCT_PF_READS: f64,
    pub PCT_PF_UQ_READS: f64,
    pub PCT_PF_UQ_READS_ALIGNED: f64,
    pub MEAN_TARGET_COVERAGE: f64,
    pub MEDIAN_TARGET_COVERAGE: f64,
    pub MAX_TARGET_COVERAGE: i64,
    pub MIN_TARGET_COVERAGE: i64,
    pub ZERO_CVG_TARGETS_PCT: f64,
    pub PCT_EXC_DUPE: f64,
    pub PCT_EXC_ADAPTER: f64,
    pub PCT_EXC_MAPQ: f64,
    pub PCT_EXC_BASEQ: f64,
    pub PCT_EXC_OVERLAP: f64,
    pub PCT_EXC_OFF_TARGET: f64,
    pub FOLD_80_BASE_PENALTY: f64,
    pub PCT_TARGET_BASES_1X: f64,
    pub PCT_TARGET_BASES_2X: f64,
    pub PCT_TARGET_BASES_10X: f64,
    pub PCT_TARGET_BASES_20X: f64,
    pub PCT_TARGET_BASES_30X: f64,
    pub PCT_TARGET_BASES_40X: f64,
    pub PCT_TARGET_BASES_50X: f64,
    pub PCT_TARGET_BASES_100X: f64,
    pub PCT_TARGET_BASES_250X: f64,
    pub PCT_TARGET_BASES_500X: f64,
    pub PCT_TARGET_BASES_1000X: f64,
    pub PCT_TARGET_BASES_2500X: f64,
    pub PCT_TARGET_BASES_5000X: f64,
    pub PCT_TARGET_BASES_10000X: f64,
    pub PCT_TARGET_BASES_25000X: f64,
    pub PCT_TARGET_BASES_50000X: f64,
    pub PCT_TARGET_BASES_100000X: f64,
    pub AT_DROPOUT: f64,
    pub GC_DROPOUT: f64,
    pub HET_SNP_SENSITIVITY: f64,
    pub HET_SNP_Q: f64,
    pub multilevel: MultilevelMetrics,
}

impl PanelMetricsBase {
    pub fn new() -> Self {
        Self::default()
    }
}

impl std::ops::Deref for PanelMetricsBase {
    type Target = MultilevelMetrics;
    fn deref(&self) -> &Self::Target {
        &self.multilevel
    }
}

impl std::ops::DerefMut for PanelMetricsBase {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.multilevel
    }
}

impl MetricBean for PanelMetricsBase {
    const CLASS: &'static str = "picard.analysis.directed.PanelMetricsBase";
    metric_fields!(
        TARGET_TERRITORY,
        GENOME_SIZE,
        TOTAL_READS,
        PF_READS,
        PF_BASES,
        PF_UNIQUE_READS,
        PF_UQ_READS_ALIGNED,
        PF_BASES_ALIGNED,
        PF_UQ_BASES_ALIGNED,
        ON_TARGET_BASES,
        PCT_PF_READS,
        PCT_PF_UQ_READS,
        PCT_PF_UQ_READS_ALIGNED,
        MEAN_TARGET_COVERAGE,
        MEDIAN_TARGET_COVERAGE,
        MAX_TARGET_COVERAGE,
        MIN_TARGET_COVERAGE,
        ZERO_CVG_TARGETS_PCT,
        PCT_EXC_DUPE,
        PCT_EXC_ADAPTER,
        PCT_EXC_MAPQ,
        PCT_EXC_BASEQ,
        PCT_EXC_OVERLAP,
        PCT_EXC_OFF_TARGET,
        FOLD_80_BASE_PENALTY,
        PCT_TARGET_BASES_1X,
        PCT_TARGET_BASES_2X,
        PCT_TARGET_BASES_10X,
        PCT_TARGET_BASES_20X,
        PCT_TARGET_BASES_30X,
        PCT_TARGET_BASES_40X,
        PCT_TARGET_BASES_50X,
        PCT_TARGET_BASES_100X,
        PCT_TARGET_BASES_250X,
        PCT_TARGET_BASES_500X,
        PCT_TARGET_BASES_1000X,
        PCT_TARGET_BASES_2500X,
        PCT_TARGET_BASES_5000X,
        PCT_TARGET_BASES_10000X,
        PCT_TARGET_BASES_25000X,
        PCT_TARGET_BASES_50000X,
        PCT_TARGET_BASES_100000X,
        AT_DROPOUT,
        GC_DROPOUT,
        HET_SNP_SENSITIVITY,
        HET_SNP_Q,
        SAMPLE,
        LIBRARY,
        READ_GROUP,
    );
}
