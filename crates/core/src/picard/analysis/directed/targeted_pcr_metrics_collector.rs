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

//! Port of picard/analysis/directed/TargetedPcrMetricsCollector.java (owner: T18).
#![allow(non_snake_case, clippy::too_many_arguments)]
use super::{
    target_metrics::TargetMetrics, target_metrics_collector::TargetMetricsCollector,
    targeted_pcr_metrics::TargetedPcrMetrics,
};
use crate::picard::{
    analysis::metric_accumulation_level::MetricAccumulationLevel,
    metrics::multilevel_metrics::MetricBean,
};
use ruhtsjdk::htsjdk::samtools::{
    SAMReadGroupRecord, reference::ReferenceSequenceFile, util::IntervalList,
};
use rupicard_jdk::java::lang::throwable::JResult;
use std::path::PathBuf;
pub struct TargetedPcrMetricsCollector {
    pub inner: TargetMetricsCollector,
}
impl std::ops::Deref for TargetedPcrMetricsCollector {
    type Target = TargetMetricsCollector;
    fn deref(&self) -> &Self::Target {
        &self.inner
    }
}
impl std::ops::DerefMut for TargetedPcrMetricsCollector {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.inner
    }
}
impl TargetedPcrMetricsCollector {
    pub fn new(
        accumulation: &[MetricAccumulationLevel],
        groups: &[SAMReadGroupRecord],
        reference: Option<&mut dyn ReferenceSequenceFile>,
        per_target: Option<PathBuf>,
        per_base: Option<PathBuf>,
        targets: &IntervalList,
        probes: &IntervalList,
        name: Option<String>,
        near: i32,
        mapq: i32,
        baseq: i32,
        clip: bool,
        cap: i32,
        sample_size: i32,
    ) -> JResult<Self> {
        Self::newWithOptions(
            accumulation,
            groups,
            reference,
            per_target,
            per_base,
            targets,
            probes,
            name,
            near,
            mapq,
            baseq,
            clip,
            false,
            false,
            cap,
            sample_size,
        )
    }
    pub fn newWithOptions(
        accumulation: &[MetricAccumulationLevel],
        groups: &[SAMReadGroupRecord],
        reference: Option<&mut dyn ReferenceSequenceFile>,
        per_target: Option<PathBuf>,
        per_base: Option<PathBuf>,
        targets: &IntervalList,
        probes: &IntervalList,
        name: Option<String>,
        near: i32,
        mapq: i32,
        baseq: i32,
        clip: bool,
        no_side_effects: bool,
        indels: bool,
        cap: i32,
        sample_size: i32,
    ) -> JResult<Self> {
        Ok(Self {
            inner: TargetMetricsCollector::newWithOptions(
                accumulation,
                groups,
                reference,
                per_target,
                per_base,
                targets,
                probes,
                name,
                near,
                mapq,
                baseq,
                clip,
                no_side_effects,
                indels,
                cap,
                sample_size,
                |m| Ok(Self::convertMetric(m)?.to_metric_base()),
            )?,
        })
    }

    pub fn convertMetric(t: &TargetMetrics) -> JResult<TargetedPcrMetrics> {
        let mut m = TargetedPcrMetrics::new();
        TargetMetricsCollector::reflectiveCopy(
            t,
            &mut m,
            Some(&[
                "PROBE_SET",
                "PROBE_TERRITORY",
                "ON_PROBE_BASES",
                "NEAR_PROBE_BASES",
                "OFF_PROBE_BASES",
                "PCT_SELECTED_BASES",
                "PCT_OFF_PROBE",
                "ON_PROBE_VS_SELECTED",
                "MEAN_PROBE_COVERAGE",
            ]),
            Some(&[
                "CUSTOM_AMPLICON_SET",
                "AMPLICON_TERRITORY",
                "ON_AMPLICON_BASES",
                "NEAR_AMPLICON_BASES",
                "OFF_AMPLICON_BASES",
                "PCT_AMPLIFIED_BASES",
                "PCT_OFF_AMPLICON",
                "ON_AMPLICON_VS_SELECTED",
                "MEAN_AMPLICON_COVERAGE",
            ]),
        )?;
        Ok(m)
    }
}
