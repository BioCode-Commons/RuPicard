//! Port of picard/analysis/directed/CollectTargetedPcrMetrics.java (owner: T18).
#![allow(non_snake_case)]
use super::{
    collect_targeted_metrics::{CollectTargetedMetrics, PanelOptions},
    target_metrics_collector::TargetMetricsCollector,
    targeted_pcr_metrics_collector::TargetedPcrMetricsCollector,
};
use crate::picard::{
    analysis::metric_accumulation_level::MetricAccumulationLevel,
    cmdline::command_line_program::NativeResult,
};
use ruhtsjdk::htsjdk::samtools::{
    SAMReadGroupRecord, reference::ReferenceSequenceFile, util::IntervalList,
};
use std::path::PathBuf;
#[derive(Default)]
pub struct CollectTargetedPcrMetrics {
    pub base: PanelOptions,
    pub AMPLICON_INTERVALS: PathBuf,
    pub CUSTOM_AMPLICON_SET_NAME: Option<String>,
}
impl CollectTargetedMetrics for CollectTargetedPcrMetrics {
    fn className(&self) -> &'static str {
        "CollectTargetedPcrMetrics"
    }
    fn getProbeIntervals(&self) -> NativeResult<IntervalList> {
        Ok(IntervalList::fromFile(&self.AMPLICON_INTERVALS)?)
    }
    fn getProbeSetName(&self) -> String {
        self.CUSTOM_AMPLICON_SET_NAME
            .clone()
            .unwrap_or_else(|| Self::renderProbeNameFromFile(&self.AMPLICON_INTERVALS))
    }
    fn options(&self) -> &PanelOptions {
        &self.base
    }
    fn makeCollector(
        &self,
        accumulation: &[MetricAccumulationLevel],
        groups: &[SAMReadGroupRecord],
        reference: Option<&mut dyn ReferenceSequenceFile>,
        per_target: Option<PathBuf>,
        per_base: Option<PathBuf>,
        targets: &IntervalList,
        probes: &IntervalList,
        name: Option<String>,
        near: i32,
    ) -> NativeResult<TargetMetricsCollector> {
        let p = &self.base;
        Ok(TargetedPcrMetricsCollector::newWithOptions(
            accumulation,
            groups,
            reference,
            per_target,
            per_base,
            targets,
            probes,
            name,
            near,
            p.MINIMUM_MAPPING_QUALITY,
            p.MINIMUM_BASE_QUALITY,
            p.CLIP_OVERLAPPING_READS,
            true,
            p.INCLUDE_INDELS,
            p.COVERAGE_CAP,
            p.SAMPLE_SIZE,
        )?
        .inner)
    }
}
