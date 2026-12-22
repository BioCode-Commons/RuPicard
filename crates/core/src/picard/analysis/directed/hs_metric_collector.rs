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

//! Port of picard/analysis/directed/HsMetricCollector.java (owner: T18).
#![allow(non_snake_case, clippy::too_many_arguments)]
use super::{
    hs_metrics::HsMetrics, target_metrics::TargetMetrics,
    target_metrics_collector::TargetMetricsCollector,
};
use crate::picard::sam::duplication_metrics::DuplicationMetrics;
use crate::picard::{
    analysis::metric_accumulation_level::MetricAccumulationLevel,
    metrics::multilevel_metrics::MetricBean,
};
use ruhtsjdk::htsjdk::samtools::{
    SAMReadGroupRecord, reference::ReferenceSequenceFile, util::IntervalList,
};
use rupicard_jdk::java::lang::throwable::JResult;
use std::path::PathBuf;
pub struct HsMetricCollector {
    pub inner: TargetMetricsCollector,
}
impl std::ops::Deref for HsMetricCollector {
    type Target = TargetMetricsCollector;
    fn deref(&self) -> &Self::Target {
        &self.inner
    }
}
impl std::ops::DerefMut for HsMetricCollector {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.inner
    }
}
impl HsMetricCollector {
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

    pub fn convertMetric(t: &TargetMetrics) -> JResult<HsMetrics> {
        let mut m = HsMetrics::new();
        TargetMetricsCollector::reflectiveCopy(
            t,
            &mut m,
            Some(&[
                "PROBE_SET",
                "PROBE_TERRITORY",
                "ON_PROBE_BASES",
                "NEAR_PROBE_BASES",
                "OFF_PROBE_BASES",
                "PCT_OFF_PROBE",
                "ON_PROBE_VS_SELECTED",
                "MEAN_PROBE_COVERAGE",
            ]),
            Some(&[
                "BAIT_SET",
                "BAIT_TERRITORY",
                "ON_BAIT_BASES",
                "NEAR_BAIT_BASES",
                "OFF_BAIT_BASES",
                "PCT_OFF_BAIT",
                "ON_BAIT_VS_SELECTED",
                "MEAN_BAIT_COVERAGE",
            ]),
        )?;
        m.BAIT_DESIGN_EFFICIENCY = m.TARGET_TERRITORY as f64 / m.BAIT_TERRITORY as f64;
        m.PCT_USABLE_BASES_ON_BAIT = m.ON_BAIT_BASES as f64 / t.PF_BASES as f64;
        m.PCT_USABLE_BASES_ON_TARGET = m.ON_TARGET_BASES as f64 / t.PF_BASES as f64;
        m.HS_LIBRARY_SIZE = DuplicationMetrics::estimateLibrarySize(
            t.PF_SELECTED_PAIRS,
            t.PF_SELECTED_UNIQUE_PAIRS,
        )
        .map_err(|e| rupicard_jdk::java::lang::throwable::JavaException {
            class: "java.lang.IllegalArgumentException",
            message: Some(e.to_string().into()),
        })?;
        m.HS_PENALTY_10X = Self::calculateHsPenalty(m.HS_LIBRARY_SIZE, t, 10);
        m.HS_PENALTY_20X = Self::calculateHsPenalty(m.HS_LIBRARY_SIZE, t, 20);
        m.HS_PENALTY_30X = Self::calculateHsPenalty(m.HS_LIBRARY_SIZE, t, 30);
        m.HS_PENALTY_40X = Self::calculateHsPenalty(m.HS_LIBRARY_SIZE, t, 40);
        m.HS_PENALTY_50X = Self::calculateHsPenalty(m.HS_LIBRARY_SIZE, t, 50);
        m.HS_PENALTY_100X = Self::calculateHsPenalty(m.HS_LIBRARY_SIZE, t, 100);
        Ok(m)
    }
    pub fn calculateHsPenalty(library: Option<i64>, t: &TargetMetrics, coverage_goal: i32) -> f64 {
        let Some(size) = library else { return 0. };
        let mean = t.ON_TARGET_FROM_PAIR_BASES as f64 / t.TARGET_TERRITORY as f64;
        let fold = t.FOLD_80_BASE_PENALTY;
        let pairs = t.PF_SELECTED_PAIRS;
        let unique = t.PF_SELECTED_UNIQUE_PAIRS;
        let on = t.ON_TARGET_BASES as f64 / t.PF_UQ_BASES_ALIGNED as f64;
        let goal = (coverage_goal as f64 / mean) * fold;
        let mut multiplier = goal;
        let mut increment = 1.0;
        let mut up = goal >= 1.0;
        let mut final_multiplier = -1.;
        for _ in 0..10000 {
            let estimate = DuplicationMetrics::estimateRoi(size, multiplier, pairs, unique);
            if (estimate - goal).abs() / goal <= 0.001 {
                final_multiplier = multiplier;
                break;
            }
            if estimate > goal && up || estimate < goal && !up {
                increment /= 2.;
                up = !up;
            }
            multiplier += if up { increment } else { -increment };
        }
        if final_multiplier == -1.0 {
            return -1.0;
        }
        let fraction = (unique as f64 * goal) / (pairs as f64 * final_multiplier);
        (1.0 / fraction) * fold * (1.0 / on)
    }
}
