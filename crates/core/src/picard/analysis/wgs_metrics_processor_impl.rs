//! Native implementation of picard.analysis.WgsMetricsProcessorImpl.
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

use super::wgs_metrics_processor::{WgsFilter, WgsMetricFile, WgsMetricsProcessor, WgsPairFilter};
use crate::helpers::exceptions::{self, null};
use crate::helpers::progress::PositionLogger;
use ruhtsjdk::htsjdk::samtools::{
    reference::{ReferenceSequence, ReferenceSequenceFileWalker},
    util::{
        AbstractLocusInfo, CountedLocus, CountingLocusIterator, EdgeReadIterator,
        EdgingRecordAndOffset, Locatable, Locus, LocusCounter, Log,
    },
};
use rupicard_jdk::java::lang::throwable::{JResult, ThrowableRef};

pub trait WgsLoci {
    type Locus: Locus + Locatable;
    fn has_next(&mut self) -> Result<bool, ThrowableRef>;
    fn next_locus(&mut self) -> Result<Option<&Self::Locus>, ThrowableRef>;
}
macro_rules! locus_source {
    ($iterator:ty, $locus:ty $(, $counter:ident)?) => {
        impl$(<$counter: LocusCounter>)? WgsLoci for $iterator {
            type Locus = $locus;
            fn has_next(&mut self) -> Result<bool, ThrowableRef> {
                self.hasNext().map_err(|e| exceptions::of(&e))
            }
            fn next_locus(&mut self) -> Result<Option<&$locus>, ThrowableRef> {
                self.lendLocus().map_err(|e| exceptions::of(&e))
            }
        }
    };
}
locus_source!(CountingLocusIterator<'_, '_, C>, CountedLocus<C>, C);
locus_source!(
    EdgeReadIterator<'_, '_>,
    AbstractLocusInfo<EdgingRecordAndOffset>
);

pub trait WgsReferences {
    fn sequence(&mut self, index: i32) -> Result<Option<&ReferenceSequence>, ThrowableRef>;
}
impl WgsReferences for ReferenceSequenceFileWalker<'_> {
    fn sequence(&mut self, index: i32) -> Result<Option<&ReferenceSequence>, ThrowableRef> {
        self.get(index).map(Some).map_err(|e| exceptions::of(&e))
    }
}

pub trait WgsProgress {
    fn record_locus(&mut self, name: Option<&str>, position: i32) -> JResult<bool>;
}
impl WgsProgress for PositionLogger {
    fn record_locus(&mut self, name: Option<&str>, position: i32) -> JResult<bool> {
        Ok(self.recordPosition(name, position))
    }
}

/// Borrow both arrays at the end of each successful pass, including a stopped pass.
pub struct WgsHistograms<'a> {
    pub coverage_cap: i32,
    pub unfiltered_depth: &'a [i64],
    pub unfiltered_base_q: &'a [i64],
}
impl WgsHistograms<'_> {
    fn consistent(&self) -> JResult<bool> {
        let quality = self
            .unfiltered_base_q
            .iter()
            .copied()
            .fold(0_i64, i64::wrapping_add);
        let mut depth = 0_i64;
        for i in 0..=self.coverage_cap {
            let count = self.unfiltered_depth.get(i as usize).ok_or_else(|| {
                exceptions::error(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!(
                        "Index {i} out of bounds for length {}",
                        self.unfiltered_depth.len()
                    ),
                )
            })?;
            depth = depth.wrapping_add(i64::from(i).wrapping_mul(*count));
        }
        Ok(quality == depth)
    }
}

/// Operations used on AbstractWgsMetricsCollector. Implementations own the
/// collection policy, histogram storage and metrics emission.
pub trait WgsCollector<L> {
    fn reference_base_n(
        &mut self,
        position: i32,
        reference: Option<&ReferenceSequence>,
    ) -> JResult<bool>;
    fn add_info(
        &mut self,
        info: &L,
        reference: Option<&ReferenceSequence>,
        reference_base_n: bool,
    ) -> JResult<()>;
    fn time_to_stop(&mut self, processed: i64) -> JResult<bool>;
    fn set_counter(&mut self, counter: i64) -> JResult<()>;
    fn finish_batches(&mut self) {}
    fn histograms(&self) -> WgsHistograms<'_>;
    fn write_metrics(
        &mut self,
        file: Option<WgsMetricFile>,
        include_bq_histogram: bool,
        dupe_filter: Option<WgsFilter>,
        adapter_filter: Option<WgsFilter>,
        mapq_filter: Option<WgsFilter>,
        pair_filter: Option<WgsPairFilter>,
    ) -> JResult<()>;
}

pub struct WgsMetricsProcessorImpl<'a, L> {
    iterator: Option<&'a mut dyn WgsLoci<Locus = L>>,
    ref_walker: Option<&'a mut dyn WgsReferences>,
    collector: Option<&'a mut dyn WgsCollector<L>>,
    progress: Option<&'a mut dyn WgsProgress>,
    log: Log,
}

impl<'a, L> WgsMetricsProcessorImpl<'a, L> {
    pub fn new(
        iterator: Option<&'a mut dyn WgsLoci<Locus = L>>,
        ref_walker: Option<&'a mut dyn WgsReferences>,
        collector: Option<&'a mut dyn WgsCollector<L>>,
        progress: Option<&'a mut dyn WgsProgress>,
    ) -> Self {
        Self {
            iterator,
            ref_walker,
            collector,
            progress,
            log: crate::helpers::lifecycle::log("picard.analysis.WgsMetricsProcessorImpl"),
        }
    }
}

#[allow(non_snake_case)]
impl<L: Locus + Locatable> WgsMetricsProcessor for WgsMetricsProcessorImpl<'_, L> {
    #[inline(always)]
    fn processFile(&mut self) -> Result<(), ThrowableRef> {
        let mut counter = 0_i64;
        let iterator=self.iterator.as_deref_mut().ok_or_else(||null(
            "Cannot invoke \"htsjdk.samtools.util.AbstractLocusIterator.hasNext()\" because \"this.iterator\" is null"
        ))?;
        while iterator.has_next()? {
            let info=iterator.next_locus()?.ok_or_else(||null(
                "Cannot invoke \"htsjdk.samtools.util.AbstractLocusInfo.getSequenceIndex()\" because \"info\" is null"
            ))?;
            let index = info.getSequenceIndex();
            let reference=self.ref_walker.as_deref_mut().ok_or_else(||null(
                "Cannot invoke \"htsjdk.samtools.reference.ReferenceSequenceFileWalker.get(int)\" because \"this.refWalker\" is null"
            ))?.sequence(index)?;
            let collector=self.collector.as_deref_mut().ok_or_else(||null(
                "Cannot invoke \"picard.analysis.AbstractWgsMetricsCollector.isReferenceBaseN(int, htsjdk.samtools.reference.ReferenceSequence)\" because \"this.collector\" is null"
            ))?;
            let no_call = collector.reference_base_n(info.getPosition(), reference)?;
            collector.add_info(info, reference, no_call)?;
            if no_call {
                continue;
            }
            self.progress.as_deref_mut().ok_or_else(||null(
                "Cannot invoke \"htsjdk.samtools.util.ProgressLogger.record(String, int)\" because \"this.progress\" is null"
            ))?.record_locus(info.getContig(), info.getPosition())?;
            counter = counter.wrapping_add(1);
            if collector.time_to_stop(counter)? {
                break;
            }
            collector.set_counter(counter)?;
        }
        let collector=self.collector.as_deref_mut().ok_or_else(||null(
            "Cannot read field \"unfilteredBaseQHistogramArray\" because \"this.collector\" is null"
        ))?;
        collector.finish_batches();
        let histograms = collector.histograms();
        if !histograms.consistent()? {
            self.log
                .error(["Coverage and baseQ distributions contain different amount of bases!"]);
        }
        Ok(())
    }

    fn addToMetricsFile(
        &mut self,
        file: Option<WgsMetricFile>,
        include_bq_histogram: bool,
        dupe_filter: Option<WgsFilter>,
        adapter_filter: Option<WgsFilter>,
        mapq_filter: Option<WgsFilter>,
        pair_filter: Option<WgsPairFilter>,
    ) -> JResult<()> {
        self.collector.as_deref_mut().ok_or_else(||null(concat!(
            "Cannot invoke \"picard.analysis.AbstractWgsMetricsCollector.addToMetricsFile(htsjdk.samtools.metrics.MetricsFile, ",
            "boolean, picard.filter.CountingFilter, picard.filter.CountingFilter, picard.filter.CountingFilter, ",
            "picard.filter.CountingPairedFilter)\" because \"this.collector\" is null"
        )))?.write_metrics(file,include_bq_histogram,dupe_filter,adapter_filter,mapq_filter,pair_filter)
    }
}

#[cfg(test)]
mod processor_tests {
    use super::*;

    #[test]
    fn histogram_uses_every_quality_bucket_and_counts_the_cap() {
        let mut hist = WgsHistograms {
            coverage_cap: 2,
            unfiltered_depth: &[20, 3, 1, 200],
            unfiltered_base_q: &[1, 2, 0, 2],
        };
        assert!(hist.consistent().unwrap());
        hist.unfiltered_base_q = &[1, 2, 0, 3];
        assert!(!hist.consistent().unwrap());
        hist.coverage_cap = 4;
        assert_eq!(
            hist.consistent().unwrap_err().class,
            "java.lang.ArrayIndexOutOfBoundsException"
        );
    }

    #[test]
    fn histogram_uses_java_long_arithmetic() {
        let hist = WgsHistograms {
            coverage_cap: 2,
            unfiltered_depth: &[0, 1, 1_i64 << 62],
            unfiltered_base_q: &[i64::MAX, 2],
        };
        assert!(hist.consistent().unwrap());
    }

    #[test]
    fn constructor_is_lazy_and_each_entry_point_dereferences_its_own_inputs() {
        let mut p = WgsMetricsProcessorImpl::<AbstractLocusInfo<()>>::new(None, None, None, None);
        let run = p.processFile().unwrap_err();
        let write = p
            .addToMetricsFile(None, false, None, None, None, None)
            .unwrap_err();
        assert_eq!(run.class(), "java.lang.NullPointerException");
        assert_eq!(write.class, run.class());
        assert_ne!(run.getMessage().as_deref(), write.message.as_ref());
    }
}
