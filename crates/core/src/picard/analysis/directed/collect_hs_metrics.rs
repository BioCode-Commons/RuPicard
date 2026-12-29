/*
 * The MIT License
 *
 * Copyright (c) 2009 The Broad Institute
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 */
//! Port of picard/analysis/directed/CollectHsMetrics.java (owner: T18).
#![allow(non_snake_case)]
use super::{
    collect_targeted_metrics::{CollectTargetedMetrics, PanelOptions},
    hs_metric_collector::HsMetricCollector,
    target_metrics_collector::TargetMetricsCollector,
};
use crate::picard::{
    analysis::metric_accumulation_level::MetricAccumulationLevel,
    cmdline::command_line_program::NativeResult,
};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use ruhtsjdk::htsjdk::samtools::{
    SAMReadGroupRecord, reference::ReferenceSequenceFile, util::IntervalList,
};
use std::path::PathBuf;
pub struct CollectHsMetrics {
    pub base: PanelOptions,
    pub BAIT_INTERVALS: Vec<PathBuf>,
    pub BAIT_SET_NAME: Option<String>,
}
impl Default for CollectHsMetrics {
    fn default() -> Self {
        Self::new()
    }
}
impl CollectHsMetrics {
    pub fn new() -> Self {
        Self {
            base: PanelOptions {
                MINIMUM_MAPPING_QUALITY: 20,
                MINIMUM_BASE_QUALITY: 20,
                CLIP_OVERLAPPING_READS: true,
                ..Default::default()
            },
            BAIT_INTERVALS: Vec::new(),
            BAIT_SET_NAME: None,
        }
    }
}
impl CollectTargetedMetrics for CollectHsMetrics {
    fn className(&self) -> &'static str {
        "CollectHsMetrics"
    }
    fn getProbeIntervals(&self) -> NativeResult<IntervalList> {
        for f in &self.BAIT_INTERVALS {
            IOUtil::assertFileIsReadable(f)?
        }
        Ok(IntervalList::fromFiles(&self.BAIT_INTERVALS)?)
    }
    fn getProbeSetName(&self) -> String {
        if let Some(n) = &self.BAIT_SET_NAME {
            return n.clone();
        }
        let mut names = self
            .BAIT_INTERVALS
            .iter()
            .map(|p| Self::renderProbeNameFromFile(p))
            .collect::<Vec<_>>();
        names.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
        names.dedup();
        names.join(".")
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
        Ok(HsMetricCollector::newWithOptions(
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
