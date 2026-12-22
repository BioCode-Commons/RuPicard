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
use ruhtsjdk::htsjdk::samtools::util::{LocusInfo, Log};
use ruhtsjdk::htsjdk::samtools::{
    reference::{ReferenceSequence, ReferenceSequenceFileWalker},
    util::{
        AbstractLocusInfo, EdgeReadIterator, EdgingRecordAndOffset, LocusIteratorError,
        ProgressLogger, RecordAndOffset, SamLocusIterator,
    },
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};

/// SamLocusIterator wraps the common offsets in a locus with extra indel data.
/// The collector still receives the original type, including that information.
pub trait ProcessorLocus {
    type Offset;
    fn locus(&self) -> &AbstractLocusInfo<Self::Offset>;
}
impl<T> ProcessorLocus for AbstractLocusInfo<T> {
    type Offset = T;
    fn locus(&self) -> &Self {
        self
    }
}
impl ProcessorLocus for LocusInfo {
    type Offset = RecordAndOffset;
    fn locus(&self) -> &AbstractLocusInfo<Self::Offset> {
        self
    }
}

pub trait WgsLoci<L> {
    fn has_next(&mut self) -> JResult<bool>;
    fn next_locus(&mut self) -> JResult<Option<L>>;
}
fn locus_error(err: LocusIteratorError) -> JavaException {
    JavaException {
        class: err.className(),
        message: err.getMessage().map(Into::into),
    }
}
macro_rules! locus_source {
    ($iterator:ty, $locus:ty) => {
        impl WgsLoci<$locus> for $iterator {
            fn has_next(&mut self) -> JResult<bool> {
                self.hasNext().map_err(locus_error)
            }
            fn next_locus(&mut self) -> JResult<Option<$locus>> {
                self.nextLocus().map_err(locus_error)
            }
        }
    };
}
locus_source!(SamLocusIterator<'_, '_>, LocusInfo);
locus_source!(
    EdgeReadIterator<'_, '_>,
    AbstractLocusInfo<EdgingRecordAndOffset>
);

pub trait WgsReferences {
    fn sequence(&mut self, index: i32) -> JResult<Option<&ReferenceSequence>>;
}
impl WgsReferences for ReferenceSequenceFileWalker<'_> {
    fn sequence(&mut self, index: i32) -> JResult<Option<&ReferenceSequence>> {
        self.get(index).map(Some).map_err(|e| JavaException {
            class: e.getClassName(),
            message: e.getMessage().map(Into::into),
        })
    }
}

pub trait WgsProgress {
    fn record_locus(&mut self, name: Option<&str>, position: i32) -> JResult<bool>;
}
impl WgsProgress for ProgressLogger {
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
            let count = self
                .unfiltered_depth
                .get(i as usize)
                .ok_or_else(|| JavaException {
                    class: "java.lang.ArrayIndexOutOfBoundsException",
                    message: Some(
                        format!(
                            "Index {i} out of bounds for length {}",
                            self.unfiltered_depth.len()
                        )
                        .into(),
                    ),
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
        info: &mut L,
        reference: Option<&ReferenceSequence>,
        reference_base_n: bool,
    ) -> JResult<()>;
    fn time_to_stop(&mut self, processed: i64) -> JResult<bool>;
    fn set_counter(&mut self, counter: i64) -> JResult<()>;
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
    iterator: Option<&'a mut dyn WgsLoci<L>>,
    ref_walker: Option<&'a mut dyn WgsReferences>,
    collector: Option<&'a mut dyn WgsCollector<L>>,
    progress: Option<&'a mut dyn WgsProgress>,
    log: Log,
}

impl<'a, L> WgsMetricsProcessorImpl<'a, L> {
    pub fn new(
        iterator: Option<&'a mut dyn WgsLoci<L>>,
        ref_walker: Option<&'a mut dyn WgsReferences>,
        collector: Option<&'a mut dyn WgsCollector<L>>,
        progress: Option<&'a mut dyn WgsProgress>,
    ) -> Self {
        Self {
            iterator,
            ref_walker,
            collector,
            progress,
            log: Log::getInstance("picard.analysis.WgsMetricsProcessorImpl"),
        }
    }
}

fn null(message: &'static str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(message.into()),
    }
}

#[allow(non_snake_case)]
impl<L: ProcessorLocus> WgsMetricsProcessor for WgsMetricsProcessorImpl<'_, L> {
    fn processFile(&mut self) -> JResult<()> {
        let mut counter = 0_i64;
        let iterator=self.iterator.as_deref_mut().ok_or_else(||null(
            "Cannot invoke \"htsjdk.samtools.util.AbstractLocusIterator.hasNext()\" because \"this.iterator\" is null"
        ))?;
        while iterator.has_next()? {
            let mut info=iterator.next_locus()?.ok_or_else(||null(
                "Cannot invoke \"htsjdk.samtools.util.AbstractLocusInfo.getSequenceIndex()\" because \"info\" is null"
            ))?;
            let index = info.locus().getSequenceIndex();
            let reference=self.ref_walker.as_deref_mut().ok_or_else(||null(
                "Cannot invoke \"htsjdk.samtools.reference.ReferenceSequenceFileWalker.get(int)\" because \"this.refWalker\" is null"
            ))?.sequence(index)?;
            let collector=self.collector.as_deref_mut().ok_or_else(||null(
                "Cannot invoke \"picard.analysis.AbstractWgsMetricsCollector.isReferenceBaseN(int, htsjdk.samtools.reference.ReferenceSequence)\" because \"this.collector\" is null"
            ))?;
            let no_call = collector.reference_base_n(info.locus().getPosition(), reference)?;
            collector.add_info(&mut info, reference, no_call)?;
            if no_call {
                continue;
            }
            let locus = info.locus();
            self.progress.as_deref_mut().ok_or_else(||null(
                "Cannot invoke \"htsjdk.samtools.util.ProgressLogger.record(String, int)\" because \"this.progress\" is null"
            ))?.record_locus(locus.getSequenceName(),locus.getPosition())?;
            counter = counter.wrapping_add(1);
            if collector.time_to_stop(counter)? {
                break;
            }
            collector.set_counter(counter)?;
        }
        let histograms=self.collector.as_deref().ok_or_else(||null(
            "Cannot read field \"unfilteredBaseQHistogramArray\" because \"this.collector\" is null"
        ))?.histograms();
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
        let mut p = WgsMetricsProcessorImpl::<LocusInfo>::new(None, None, None, None);
        let run = p.processFile().unwrap_err();
        let write = p
            .addToMetricsFile(None, false, None, None, None, None)
            .unwrap_err();
        assert_eq!(run.class, "java.lang.NullPointerException");
        assert_eq!(write.class, run.class);
        assert_ne!(run.message, write.message);
    }
}
