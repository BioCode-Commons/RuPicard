//! Port of `picard/analysis/directed/HsMetrics.java` (owner: T18).

use super::panel_metrics_base::PanelMetricsBase;
use crate::picard::metrics::multilevel_metrics::{MetricBean, metric_fields};

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct HsMetrics {
    pub BAIT_SET: Option<String>,
    pub BAIT_TERRITORY: i64,
    pub BAIT_DESIGN_EFFICIENCY: f64,
    pub ON_BAIT_BASES: i64,
    pub NEAR_BAIT_BASES: i64,
    pub OFF_BAIT_BASES: i64,
    pub PCT_SELECTED_BASES: f64,
    pub PCT_OFF_BAIT: f64,
    pub ON_BAIT_VS_SELECTED: f64,
    pub MEAN_BAIT_COVERAGE: f64,
    pub PCT_USABLE_BASES_ON_BAIT: f64,
    pub PCT_USABLE_BASES_ON_TARGET: f64,
    pub FOLD_ENRICHMENT: f64,
    pub HS_LIBRARY_SIZE: Option<i64>,
    pub HS_PENALTY_10X: f64,
    pub HS_PENALTY_20X: f64,
    pub HS_PENALTY_30X: f64,
    pub HS_PENALTY_40X: f64,
    pub HS_PENALTY_50X: f64,
    pub HS_PENALTY_100X: f64,
    pub panel: PanelMetricsBase,
}

impl HsMetrics {
    pub fn new() -> Self {
        Self::default()
    }
}

impl std::ops::Deref for HsMetrics {
    type Target = PanelMetricsBase;
    fn deref(&self) -> &Self::Target {
        &self.panel
    }
}

impl std::ops::DerefMut for HsMetrics {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.panel
    }
}

impl MetricBean for HsMetrics {
    const CLASS: &'static str = "picard.analysis.directed.HsMetrics";
    metric_fields!(
        BAIT_SET,
        BAIT_TERRITORY,
        BAIT_DESIGN_EFFICIENCY,
        ON_BAIT_BASES,
        NEAR_BAIT_BASES,
        OFF_BAIT_BASES,
        PCT_SELECTED_BASES,
        PCT_OFF_BAIT,
        ON_BAIT_VS_SELECTED,
        MEAN_BAIT_COVERAGE,
        PCT_USABLE_BASES_ON_BAIT,
        PCT_USABLE_BASES_ON_TARGET,
        FOLD_ENRICHMENT,
        HS_LIBRARY_SIZE,
        HS_PENALTY_10X,
        HS_PENALTY_20X,
        HS_PENALTY_30X,
        HS_PENALTY_40X,
        HS_PENALTY_50X,
        HS_PENALTY_100X,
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
