//! ProgressLogger for the WGS processor. Reference N positions do not
//! count towards either STOP_AFTER or the ten-million-locus boundary.

use super::collect_wgs_metrics::CLASS;
use ruhtsjdk::htsjdk::samtools::util::LocusInfo;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_spi::runtime::{self, Level};

pub(super) struct Progress {
    start: i64,
    last: Option<i64>,
    count: i64,
}
impl Progress {
    pub fn new<T: Transport>(ch: &mut Channel<T>) -> Result<Self, Fault> {
        Ok(Self {
            start: runtime::now(ch)?.0,
            last: None,
            count: 0,
        })
    }
    pub fn record<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        info: &LocusInfo,
        stop: i64,
    ) -> Result<bool, Fault> {
        if self.last.is_none() {
            self.last = Some(runtime::now(ch)?.0);
        }
        self.count += 1;
        if self.count % 10_000_000 == 0 {
            let now = runtime::now(ch)?.0;
            let period = (now - self.last.replace(now).unwrap_or(now)) / 1000;
            let s = (now - self.start) / 1000;
            let msg = runtime::format(
                ch,
                "Processed %,13d loci.  Elapsed time: %02d:%02d:%02ds.  Time for last 10,000,000: %,4ds.  Last read position: %s:%,d",
                &[
                    Value::Long(self.count),
                    Value::Long(s / 3600),
                    Value::Long(s / 60 % 60),
                    Value::Long(s % 60),
                    Value::Long(period),
                    Value::str(info.getSequenceName().unwrap_or("null")),
                    Value::Int(info.getPosition()),
                ],
            )?;
            runtime::log(ch, CLASS, Level::Info, None, &[Value::Str(msg)])?;
            ch.flush()?;
        }
        Ok(stop > 0 && self.count >= stop)
    }
}

// The iterator itself can warn on construction and at its first capped
// position. Keep the message and let HTSJDK in the JVM timestamp and filter it.
use ruhtsjdk::htsjdk::samtools::util::{Log, LogStream};
use std::{
    io::{self, Write},
    sync::mpsc,
};

struct Warnings(mpsc::Sender<Vec<u8>>);
impl Write for Warnings {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.0
            .send(bytes.to_vec())
            .map_err(|_| io::ErrorKind::BrokenPipe)?;
        Ok(bytes.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

pub(super) struct LocusLog {
    old: LogStream,
    queue: mpsc::Receiver<Vec<u8>>,
}
impl LocusLog {
    pub fn new() -> Self {
        let old = Log::getGlobalPrintStream();
        let (sender, queue) = mpsc::channel();
        Log::setGlobalPrintStream(LogStream::new(Warnings(sender)));
        Self { old, queue }
    }
    pub fn replay<T: Transport>(&self, ch: &mut Channel<T>) -> Result<(), Fault> {
        for bytes in self.queue.try_iter() {
            let line = String::from_utf8_lossy(&bytes);
            let mut fields = line.trim_end_matches('\n').splitn(4, '\t');
            if let (Some("WARNING"), Some(_), Some("AbstractLocusIterator"), Some(msg)) =
                (fields.next(), fields.next(), fields.next(), fields.next())
            {
                runtime::log(
                    ch,
                    "htsjdk.samtools.util.AbstractLocusIterator",
                    Level::Warning,
                    None,
                    &[Value::str(msg)],
                )?;
            } else {
                return Err(Fault::Internal(format!("unexpected locus log: {line}")));
            }
        }
        Ok(())
    }
}
impl Drop for LocusLog {
    fn drop(&mut self) {
        Log::setGlobalPrintStream(self.old.clone());
    }
}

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
