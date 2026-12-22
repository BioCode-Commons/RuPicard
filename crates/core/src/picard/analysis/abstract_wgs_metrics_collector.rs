//! Native implementation of picard.analysis.AbstractWgsMetricsCollector.
#![allow(non_snake_case)]
/*
 * The MIT License
 *
 * Copyright (c) 2016 The Broad Institute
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

use super::{
    collect_wgs_metrics::CollectWgsMetrics,
    wgs_metrics::WgsMetrics,
    wgs_metrics_processor::{WgsFilter, WgsMetricFile, WgsPairFilter},
    wgs_metrics_processor_impl::WgsHistograms,
};
use ruhtsjdk::htsjdk::samtools::{
    reference::ReferenceSequence,
    util::{Histogram, IntervalList, SequenceUtil},
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{cell::RefCell, rc::Rc};

pub type WgsPolicy = Rc<RefCell<CollectWgsMetrics>>;
pub type WgsIntervals = Rc<RefCell<IntervalList>>;

pub(super) fn error(class: &'static str, message: impl Into<String>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into().into()),
    }
}
pub(super) fn null(message: &'static str) -> JavaException {
    error("java.lang.NullPointerException", message)
}
pub(super) fn bounds(index: i32, len: usize) -> JavaException {
    error(
        "java.lang.ArrayIndexOutOfBoundsException",
        format!("Index {index} out of bounds for length {len}"),
    )
}
pub(super) fn bump(array: &mut [i64], index: i32) -> JResult<()> {
    let n = array.len();
    let v = array
        .get_mut(index as usize)
        .ok_or_else(|| bounds(index, n))?;
    *v = v.wrapping_add(1);
    Ok(())
}

/// Abstract addInfo declaration. Each concrete collector supplies the locus type
/// used by the processor while keeping its own native addInfo entry point.
pub trait AbstractWgsAddInfo<L> {
    fn addInfo(
        &mut self,
        info: &mut L,
        reference: Option<&ReferenceSequence>,
        referenceBaseN: bool,
    ) -> JResult<()>;
}
impl<L, C: super::wgs_metrics_processor_impl::WgsCollector<L>> AbstractWgsAddInfo<L> for C {
    fn addInfo(
        &mut self,
        info: &mut L,
        reference: Option<&ReferenceSequence>,
        referenceBaseN: bool,
    ) -> JResult<()> {
        self.add_info(info, reference, referenceBaseN)
    }
}

/// The fields of the Java abstract class are embedded in each collector.
/// WgsCollector dispatches the abstract addInfo operation for the locus type.
pub struct AbstractWgsMetricsCollector {
    pub collectWgsMetrics: WgsPolicy,
    pub unfilteredDepthHistogramArray: Vec<i64>,
    pub unfilteredBaseQHistogramArray: Vec<i64>,
    pub highQualityDepthHistogramArray: Vec<i64>,
    pub basesExcludedByBaseq: i64,
    pub basesExcludedByOverlap: i64,
    pub basesExcludedByCapping: i64,
    pub coverageCap: i32,
    pub intervals: Option<WgsIntervals>,
    usingStopAfter: bool,
    pub counter: i64,
}
impl AbstractWgsMetricsCollector {
    pub fn new(
        policy: Option<WgsPolicy>,
        coverageCap: i32,
        intervals: Option<WgsIntervals>,
    ) -> JResult<Self> {
        if coverageCap <= 0 {
            return Err(error(
                "java.lang.IllegalArgumentException",
                "Coverage cap must be positive.",
            ));
        }
        let n = coverageCap.wrapping_add(1);
        if n < 0 {
            return Err(error("java.lang.NegativeArraySizeException", n.to_string()));
        }
        if n > i32::MAX - 2 {
            return Err(error(
                "java.lang.OutOfMemoryError",
                "Requested array size exceeds VM limit",
            ));
        }
        let collectWgsMetrics = policy.ok_or_else(|| {
            null("Cannot read field \"STOP_AFTER\" because \"collectWgsMetrics\" is null")
        })?;
        let usingStopAfter = collectWgsMetrics.borrow().STOP_AFTER > 0;
        Ok(Self {
            collectWgsMetrics,
            coverageCap,
            intervals,
            usingStopAfter,
            unfilteredDepthHistogramArray: vec![0; n as usize],
            highQualityDepthHistogramArray: vec![0; n as usize],
            unfilteredBaseQHistogramArray: vec![0; i8::MAX as usize],
            basesExcludedByBaseq: 0,
            basesExcludedByOverlap: 0,
            basesExcludedByCapping: 0,
            counter: 0,
        })
    }
    pub fn addToMetricsFile(
        &self,
        file: Option<WgsMetricFile>,
        includeBQHistogram: bool,
        dupe: Option<WgsFilter>,
        adapter: Option<WgsFilter>,
        mapq: Option<WgsFilter>,
        pair: Option<WgsPairFilter>,
    ) -> JResult<()> {
        let metrics = self.getMetrics(dupe, adapter, mapq, pair)?;
        let file=file.ok_or_else(||null("Cannot invoke \"htsjdk.samtools.metrics.MetricsFile.addMetric(htsjdk.samtools.metrics.MetricBase)\" because \"file\" is null"))?;
        file.borrow_mut().addMetric(metrics.metric());
        file.borrow_mut()
            .addHistogram(self.getHighQualityDepthHistogram());
        if includeBQHistogram {
            self.addBaseQHistogram(&file)
        }
        Ok(())
    }
    pub fn addBaseQHistogram(&self, file: &WgsMetricFile) {
        file.borrow_mut()
            .addHistogram(self.getUnfilteredBaseQHistogram());
    }
    pub fn getHighQualityDepthHistogram(&self) -> Histogram<i32> {
        self.getHistogram(
            &self.highQualityDepthHistogramArray,
            "coverage",
            "high_quality_coverage_count",
        )
    }
    pub fn getUnfilteredDepthHistogram(&self) -> Histogram<i32> {
        self.getHistogram(
            &self.unfilteredDepthHistogramArray,
            "coverage",
            "unfiltered_coverage_count",
        )
    }
    pub fn getUnfilteredBaseQHistogram(&self) -> Histogram<i32> {
        self.getHistogram(
            &self.unfilteredBaseQHistogramArray,
            "baseq",
            "unfiltered_baseq_count",
        )
    }
    pub fn getHistogram(&self, array: &[i64], binLabel: &str, valueLabel: &str) -> Histogram<i32> {
        let mut hist = Histogram::withLabels(binLabel, valueLabel);
        for (i, &count) in array.iter().enumerate() {
            hist.incrementBy(i as i32, count as f64);
        }
        hist
    }
    pub fn getMetrics(
        &self,
        dupe: Option<WgsFilter>,
        adapter: Option<WgsFilter>,
        mapq: Option<WgsFilter>,
        pair: Option<WgsPairFilter>,
    ) -> JResult<WgsMetrics> {
        let policy = self.collectWgsMetrics.borrow();
        let pair = pair.map(|p| -> WgsFilter { p });
        policy.generateWgsMetrics(
            self.intervals.as_ref(),
            self.getHighQualityDepthHistogram(),
            self.getUnfilteredDepthHistogram(),
            policy.getBasesExcludedBy(adapter)?,
            policy.getBasesExcludedBy(mapq)?,
            policy.getBasesExcludedBy(dupe)?,
            policy.getBasesExcludedBy(pair)?,
            self.basesExcludedByBaseq,
            self.basesExcludedByOverlap,
            self.basesExcludedByCapping,
            self.coverageCap,
            Some(self.getUnfilteredBaseQHistogram()),
            policy.SAMPLE_SIZE,
        )
    }
    pub fn isTimeToStop(&self, processedLoci: i64) -> bool {
        self.usingStopAfter
            && processedLoci > self.collectWgsMetrics.borrow().STOP_AFTER.wrapping_sub(1)
    }
    pub fn setCounter(&mut self, counter: i64) {
        self.counter = counter
    }
    pub fn isReferenceBaseN(
        &self,
        position: i32,
        reference: Option<&ReferenceSequence>,
    ) -> JResult<bool> {
        let a=reference.ok_or_else(||null("Cannot invoke \"htsjdk.samtools.reference.ReferenceSequence.getBases()\" because \"ref\" is null"))?.getBases();
        let i = position.wrapping_sub(1);
        Ok(SequenceUtil::isNoCall(
            *a.get(i as usize).ok_or_else(|| bounds(i, a.len()))?,
        ))
    }
    pub fn histograms(&self) -> WgsHistograms<'_> {
        WgsHistograms {
            coverage_cap: self.coverageCap,
            unfiltered_depth: &self.unfilteredDepthHistogramArray,
            unfiltered_base_q: &self.unfilteredBaseQHistogramArray,
        }
    }
}
macro_rules! impl_collector {
    ($collector:ty,$locus:ty) => {
        impl super::wgs_metrics_processor_impl::WgsCollector<$locus> for $collector {
            fn reference_base_n(
                &mut self,
                pos: i32,
                r: Option<&ruhtsjdk::htsjdk::samtools::reference::ReferenceSequence>,
            ) -> rupicard_jdk::java::lang::throwable::JResult<bool> {
                self.base.isReferenceBaseN(pos, r)
            }
            fn add_info(
                &mut self,
                info: &mut $locus,
                r: Option<&ruhtsjdk::htsjdk::samtools::reference::ReferenceSequence>,
                n: bool,
            ) -> rupicard_jdk::java::lang::throwable::JResult<()> {
                self.addInfo(Some(info), r, n)
            }
            fn time_to_stop(
                &mut self,
                n: i64,
            ) -> rupicard_jdk::java::lang::throwable::JResult<bool> {
                Ok(self.base.isTimeToStop(n))
            }
            fn set_counter(&mut self, n: i64) -> rupicard_jdk::java::lang::throwable::JResult<()> {
                self.base.setCounter(n);
                Ok(())
            }
            fn histograms(&self) -> super::wgs_metrics_processor_impl::WgsHistograms<'_> {
                self.base.histograms()
            }
            fn write_metrics(
                &mut self,
                f: Option<super::wgs_metrics_processor::WgsMetricFile>,
                b: bool,
                d: Option<super::wgs_metrics_processor::WgsFilter>,
                a: Option<super::wgs_metrics_processor::WgsFilter>,
                m: Option<super::wgs_metrics_processor::WgsFilter>,
                p: Option<super::wgs_metrics_processor::WgsPairFilter>,
            ) -> rupicard_jdk::java::lang::throwable::JResult<()> {
                self.base.addToMetricsFile(f, b, d, a, m, p)
            }
        }
    };
}
pub(super) use impl_collector;
