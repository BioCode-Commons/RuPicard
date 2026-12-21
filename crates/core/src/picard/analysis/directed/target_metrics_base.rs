//! Port of `picard/analysis/directed/TargetMetricsBase.java` (owner: T18).

use super::panel_metrics_base::PanelMetricsBase;
use crate::picard::metrics::multilevel_metrics::{MetricBean, metric_fields};

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct TargetMetricsBase {
    pub PF_SELECTED_PAIRS: i64,
    pub PF_SELECTED_UNIQUE_PAIRS: i64,
    pub ON_TARGET_FROM_PAIR_BASES: i64,
    pub panel: PanelMetricsBase,
}

impl TargetMetricsBase {
    pub fn new() -> Self {
        Self::default()
    }
}

impl std::ops::Deref for TargetMetricsBase {
    type Target = PanelMetricsBase;
    fn deref(&self) -> &Self::Target {
        &self.panel
    }
}

impl std::ops::DerefMut for TargetMetricsBase {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.panel
    }
}

impl MetricBean for TargetMetricsBase {
    const CLASS: &'static str = "picard.analysis.directed.TargetMetricsBase";
    metric_fields!(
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
