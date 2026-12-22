/*
 * The MIT License
 *
 * Copyright (c) 2015 The Broad Institute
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

#![allow(non_snake_case)]

use super::{
    abstract_wgs_metrics_collector::WgsIntervals,
    collect_wgs_metrics::{CollectWgsMetrics, WgsMode},
    wgs_metrics::WgsMetrics,
};
use ruhtsjdk::htsjdk::samtools::util::Histogram;
use rupicard_jdk::java::lang::throwable::JResult;

const CLASS: &str = "picard.analysis.CollectRawWgsMetrics$RawWgsMetrics";
pub struct RawWgsMetrics {
    pub base: WgsMetrics,
}
impl Default for RawWgsMetrics {
    fn default() -> Self {
        Self::new()
    }
}
impl RawWgsMetrics {
    pub fn new() -> Self {
        Self {
            base: WgsMetrics {
                metric_class: Some(CLASS),
                ..WgsMetrics::new()
            },
        }
    }
    #[allow(clippy::too_many_arguments)]
    pub fn withHistograms(
        intervals: Option<&WgsIntervals>,
        highQualityDepthHistogram: Option<Histogram<i32>>,
        unfilteredDepthHistogram: Option<Histogram<i32>>,
        adapter: f64,
        mapq: f64,
        dupes: f64,
        pairing: f64,
        baseq: f64,
        overlap: f64,
        capping: f64,
        total: f64,
        coverageCap: i32,
        unfilteredBaseQHistogram: Option<Histogram<i32>>,
        sampleSize: i32,
    ) -> JResult<Self> {
        let mut base = WgsMetrics::withHistograms(
            intervals,
            highQualityDepthHistogram,
            unfilteredDepthHistogram,
            adapter,
            mapq,
            dupes,
            pairing,
            baseq,
            overlap,
            capping,
            total,
            coverageCap,
            unfilteredBaseQHistogram,
            sampleSize,
        )?;
        base.metric_class = Some(CLASS);
        Ok(Self { base })
    }
}
impl CollectRawWgsMetrics {
    #[allow(clippy::too_many_arguments)]
    pub fn generateWgsMetrics(
        intervals: Option<&WgsIntervals>,
        highQualityDepthHistogram: Option<Histogram<i32>>,
        unfilteredDepthHistogram: Option<Histogram<i32>>,
        adapter: f64,
        mapq: f64,
        dupes: f64,
        pairing: f64,
        baseq: f64,
        overlap: f64,
        capping: f64,
        total: f64,
        coverageCap: i32,
        unfilteredBaseQHistogram: Option<Histogram<i32>>,
        sampleSize: i32,
    ) -> JResult<WgsMetrics> {
        RawWgsMetrics::withHistograms(
            intervals,
            highQualityDepthHistogram,
            unfilteredDepthHistogram,
            adapter,
            mapq,
            dupes,
            pairing,
            baseq,
            overlap,
            capping,
            total,
            coverageCap,
            unfilteredBaseQHistogram,
            sampleSize,
        )
        .map(|metric| metric.base)
    }
}

pub struct CollectRawWgsMetrics {
    pub base: CollectWgsMetrics,
}
impl Default for CollectRawWgsMetrics {
    fn default() -> Self {
        Self::new()
    }
}
impl CollectRawWgsMetrics {
    pub fn new() -> Self {
        Self {
            base: CollectWgsMetrics {
                mode: WgsMode::Raw,
                MINIMUM_MAPPING_QUALITY: 0,
                MINIMUM_BASE_QUALITY: 3,
                COVERAGE_CAP: 100000,
                LOCUS_ACCUMULATION_CAP: 200000,
                ..Default::default()
            },
        }
    }
}
