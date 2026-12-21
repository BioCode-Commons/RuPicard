//! Port of `picard/analysis/directed/TargetMetrics.java` (owner: T18).

use super::target_metrics_base::TargetMetricsBase;
use crate::picard::metrics::multilevel_metrics::{MetricBean, metric_fields};

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct TargetMetrics {
    pub PROBE_SET: Option<String>,
    pub PROBE_TERRITORY: i64,
    pub ON_PROBE_BASES: i64,
    pub NEAR_PROBE_BASES: i64,
    pub OFF_PROBE_BASES: i64,
    pub PCT_SELECTED_BASES: f64,
    pub PCT_OFF_PROBE: f64,
    pub ON_PROBE_VS_SELECTED: f64,
    pub MEAN_PROBE_COVERAGE: f64,
    pub FOLD_ENRICHMENT: f64,
    pub target: TargetMetricsBase,
}

impl TargetMetrics {
    pub fn new() -> Self {
        Self::default()
    }
}

impl std::ops::Deref for TargetMetrics {
    type Target = TargetMetricsBase;
    fn deref(&self) -> &Self::Target {
        &self.target
    }
}

impl std::ops::DerefMut for TargetMetrics {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.target
    }
}

impl MetricBean for TargetMetrics {
    const CLASS: &'static str = "picard.analysis.directed.TargetMetrics";
    metric_fields!(
        PROBE_SET,
        PROBE_TERRITORY,
        ON_PROBE_BASES,
        NEAR_PROBE_BASES,
        OFF_PROBE_BASES,
        PCT_SELECTED_BASES,
        PCT_OFF_PROBE,
        ON_PROBE_VS_SELECTED,
        MEAN_PROBE_COVERAGE,
        FOLD_ENRICHMENT,
        PF_SELECTED_PAIRS,
        PF_SELECTED_UNIQUE_PAIRS,
        ON_TARGET_FROM_PAIR_BASES,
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
