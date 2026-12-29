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
    collect_raw_wgs_metrics::CollectRawWgsMetrics,
    collect_wgs_metrics_with_non_zero_coverage::{
        CollectWgsMetricsWithNonZeroCoverage, WgsMetricsWithNonZeroCoverageCollector,
    },
};
use crate::helpers::paths::absolute_path;
use crate::helpers::{
    exceptions::{self, error, null},
    progress::PositionLogger,
    wgs_read_counter::WgsReadCounter,
};
use crate::picard::util::sequence_dictionary_utils::SequenceDictionaryUtils;
use ruhtsjdk::htsjdk::samtools::reference::ReferenceSequenceFileWalker;
use std::rc::Rc;
const CLASS: &str = "picard.analysis.CollectWgsMetrics";
#[derive(Clone, Copy, Default)]
pub enum WgsMode {
    #[default]
    Standard,
    Raw,
    NonZero,
}
// Native policy and ordinary collector used by WgsMetricsProcessorImpl.
use super::{
    abstract_wgs_metrics_collector::{
        AbstractWgsMetricsCollector, WgsIntervals, WgsPolicy, bump, impl_collector,
    },
    fast_wgs_metrics_collector::FastWgsMetricsCollector,
    wgs_metrics::WgsMetrics,
    wgs_metrics_processor::WgsFilter,
};
use ruhtsjdk::htsjdk::samtools::{
    reference::ReferenceSequence,
    util::{CountedLocus, CountingLocusIterator, Histogram},
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
#[allow(non_snake_case)]
pub struct CollectWgsMetrics {
    pub mode: WgsMode,
    pub INPUT: Option<PathBuf>,
    pub OUTPUT: Option<PathBuf>,
    pub REFERENCE_SEQUENCE: Option<PathBuf>,
    pub intervalArgumentCollection: CollectWgsMetricsIntervalArgumentCollection,
    pub THEORETICAL_SENSITIVITY_OUTPUT: Option<PathBuf>,
    pub ALLELE_FRACTION: Vec<f64>,
    pub INTERVALS: Option<PathBuf>,
    pub header: Option<SAMFileHeader>,
    pub log: Log,

    pub MINIMUM_MAPPING_QUALITY: i32,
    pub MINIMUM_BASE_QUALITY: i32,
    pub COVERAGE_CAP: i32,
    pub LOCUS_ACCUMULATION_CAP: i32,
    pub STOP_AFTER: i64,
    pub INCLUDE_BQ_HISTOGRAM: bool,
    pub COUNT_UNPAIRED: bool,
    pub SAMPLE_SIZE: i32,
    pub USE_FAST_ALGORITHM: bool,
    pub READ_LENGTH: i32,
}
impl Default for CollectWgsMetrics {
    fn default() -> Self {
        Self {
            mode: WgsMode::Standard,
            INPUT: None,
            OUTPUT: None,
            REFERENCE_SEQUENCE: None,
            intervalArgumentCollection: Self::makeIntervalArgumentCollection(),
            THEORETICAL_SENSITIVITY_OUTPUT: None,
            ALLELE_FRACTION: Self::DEFAULT_ALLELE_FRACTIONS.to_vec(),
            INTERVALS: None,
            header: None,
            log: crate::helpers::lifecycle::log(CLASS),
            MINIMUM_MAPPING_QUALITY: 20,
            MINIMUM_BASE_QUALITY: 20,
            COVERAGE_CAP: 250,
            LOCUS_ACCUMULATION_CAP: 100000,
            STOP_AFTER: -1,
            INCLUDE_BQ_HISTOGRAM: false,
            COUNT_UNPAIRED: false,
            SAMPLE_SIZE: 10000,
            USE_FAST_ALGORITHM: false,
            READ_LENGTH: 150,
        }
    }
}
pub enum Collector {
    Fast(FastWgsMetricsCollector),
    Ordinary(WgsMetricsCollector),
}
#[allow(non_snake_case)]
impl CollectWgsMetrics {
    pub fn getCollector(
        policy: WgsPolicy,
        coverageCap: i32,
        intervals: Option<WgsIntervals>,
    ) -> JResult<Collector> {
        let fast = policy.borrow().USE_FAST_ALGORITHM;
        if fast {
            Ok(Collector::Fast(FastWgsMetricsCollector::new(
                Some(policy),
                coverageCap,
                intervals,
            )?))
        } else {
            Ok(Collector::Ordinary(WgsMetricsCollector::new(
                Some(policy),
                coverageCap,
                intervals,
            )?))
        }
    }
    pub fn getBasesExcludedBy(&self, filter: Option<WgsFilter>) -> JResult<i64> {
        Ok(filter.ok_or_else(||null("Cannot invoke \"picard.filter.CountingFilter.getFilteredBases()\" because \"filter\" is null"))?.borrow().getFilteredBases())
    }
    #[allow(clippy::too_many_arguments)]
    pub fn generateWgsMetrics(
        &self,
        intervals: Option<&WgsIntervals>,
        high: Histogram<i32>,
        depth: Histogram<i32>,
        adapter: i64,
        mapq: i64,
        dupes: i64,
        pairing: i64,
        baseq: i64,
        overlap: i64,
        capping: i64,
        cap: i32,
        qualities: Option<Histogram<i32>>,
        sampleSize: i32,
    ) -> JResult<WgsMetrics> {
        let total = high
            .getSum()
            .map_err(|m| error("java.lang.IllegalArgumentException", m))?;
        let all = total
            + dupes as f64
            + adapter as f64
            + mapq as f64
            + pairing as f64
            + baseq as f64
            + overlap as f64
            + capping as f64;
        let ratio = |n: i64| if all == 0.0 { 0.0 } else { n as f64 / all };
        self.generateWgsMetricsPercent(
            intervals,
            high,
            depth,
            ratio(adapter),
            ratio(mapq),
            ratio(dupes),
            ratio(pairing),
            ratio(baseq),
            ratio(overlap),
            ratio(capping),
            if all == 0.0 { 0.0 } else { (all - total) / all },
            cap,
            qualities,
            sampleSize,
        )
    }
    #[allow(clippy::too_many_arguments)]
    pub fn generateWgsMetricsPercent(
        &self,
        intervals: Option<&WgsIntervals>,
        high: Histogram<i32>,
        depth: Histogram<i32>,
        adapter: f64,
        mapq: f64,
        dupes: f64,
        pairing: f64,
        baseq: f64,
        overlap: f64,
        capping: f64,
        total: f64,
        cap: i32,
        qualities: Option<Histogram<i32>>,
        sampleSize: i32,
    ) -> JResult<WgsMetrics> {
        let generate = match self.mode {
            WgsMode::Standard => WgsMetrics::withHistograms,
            WgsMode::Raw => CollectRawWgsMetrics::generateWgsMetrics,
            WgsMode::NonZero => CollectWgsMetricsWithNonZeroCoverage::generateWgsMetrics,
        };
        generate(
            intervals,
            Some(high),
            Some(depth),
            adapter,
            mapq,
            dupes,
            pairing,
            baseq,
            overlap,
            capping,
            total,
            cap,
            qualities,
            sampleSize,
        )
    }
}
/// A position with the counts of its reads in place of the list of reads.
pub type WgsLocus = CountedLocus<WgsReadCounter>;

pub struct WgsMetricsCollector {
    pub base: AbstractWgsMetricsCollector,
}
#[allow(non_snake_case)]
impl WgsMetricsCollector {
    pub fn new(
        policy: Option<WgsPolicy>,
        coverageCap: i32,
        intervals: Option<WgsIntervals>,
    ) -> JResult<Self> {
        Ok(Self {
            base: AbstractWgsMetricsCollector::new(policy, coverageCap, intervals)?,
        })
    }
    fn finish_batches(&mut self) {
        self.base.finish_batches();
    }
    // Equivalence: EQP-WGS-COUNTS
    pub fn addInfo(
        &mut self,
        info: Option<&WgsLocus>,
        _r: Option<&ReferenceSequence>,
        referenceBaseN: bool,
    ) -> JResult<()> {
        if referenceBaseN {
            return Ok(());
        }
        let info = info.ok_or_else(|| {
            null("Cannot invoke \"htsjdk.samtools.util.AbstractLocusInfo.getRecordAndOffsets()\" because \"info\" is null")
        })?;
        // WgsReadCounter has done Picard's loop over the reads. See docs/EQUIVALENCES.md.
        if let Some(batches) = &self.base.batches
            && info.size() != 0
            && batches.borrow_mut().locus(info.getPosition())
        {
            return Ok(());
        }
        let counts = info.counts();
        let pileup = counts.pileup;
        let depth = counts.qualities.len() as i32;
        let b = &mut self.base;
        for &quality in &counts.qualities {
            bump(&mut b.unfilteredBaseQHistogramArray, i32::from(quality))?;
        }
        if let Some(failure) = &counts.failure {
            return Err((**failure).clone());
        }
        b.basesExcludedByBaseq = b
            .basesExcludedByBaseq
            .wrapping_add(i64::from(info.size() - pileup - counts.overlaps));
        b.basesExcludedByOverlap = b
            .basesExcludedByOverlap
            .wrapping_add(i64::from(counts.overlaps));
        let high = pileup.min(b.coverageCap);
        if high < pileup {
            b.basesExcludedByCapping = b
                .basesExcludedByCapping
                .wrapping_add(i64::from(pileup.wrapping_sub(b.coverageCap)))
        }
        bump(&mut b.highQualityDepthHistogramArray, high)?;
        bump(&mut b.unfilteredDepthHistogramArray, depth)
    }
}
impl_collector!(WgsMetricsCollector, WgsLocus);

use super::{
    collect_quality_yield_metrics::metrics_file,
    theoretical_sensitivity::TheoreticalSensitivity,
    wgs_metrics_processor::{WgsMetricFile, WgsMetricsProcessor, WgsPairFilter},
    wgs_metrics_processor_impl::{
        WgsCollector, WgsLoci, WgsMetricsProcessorImpl, WgsProgress, WgsReferences,
    },
};
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    filter::{
        counting_adapter_filter::CountingAdapterFilter,
        counting_duplicate_filter::CountingDuplicateFilter,
        counting_map_q_filter::CountingMapQFilter, counting_paired_filter::CountingPairedFilter,
    },
    metrics::multilevel_metrics::MetricBean,
};
use ruhtsjdk::htsjdk::samtools::{
    FactorySamReader, SAMFileHeader, SAMRecord, SAMRecordError, SamReader, SamReaderFactory,
    filter::{SamRecordFilter, SecondaryAlignmentFilter},
    util::{
        EdgeReadIterator, IOUtil, Interval, IntervalList, Locatable, Locus, Log, ProgressLogger,
    },
};
use std::{
    cell::RefCell,
    path::{Path, PathBuf},
    time::SystemTime,
};

#[derive(Default)]
#[allow(non_snake_case)]
pub struct CollectWgsMetricsIntervalArgumentCollection {
    pub INTERVALS: Option<PathBuf>,
}
#[allow(non_snake_case)]
impl CollectWgsMetricsIntervalArgumentCollection {
    pub fn getIntervalFile(&self) -> Option<&Path> {
        self.INTERVALS.as_deref()
    }
}
pub enum WgsIterator<'a> {
    Fast(EdgeReadIterator<'a, 'static>),
    Ordinary(CountingLocusIterator<'a, 'static, WgsReadCounter>),
}
struct Counted(WgsFilter);
impl SamRecordFilter for Counted {
    fn filterOut(&mut self, r: &SAMRecord) -> Result<bool, SAMRecordError> {
        self.0
            .borrow_mut()
            .filterOut(r)
            .map_err(|e| match e.downcast::<SAMRecordError>() {
                Ok(e) => *e,
                Err(e) => match e.downcast::<JavaException>() {
                    Ok(e) => exceptions::as_record_error(*e),
                    Err(e) => SAMRecordError::IllegalArgument(e.to_string()),
                },
            })
    }
    fn filterOutPair(&mut self, r: &SAMRecord, s: &SAMRecord) -> Result<bool, SAMRecordError> {
        self.0
            .borrow_mut()
            .filterOutPair(r, s)
            .map_err(|e| SAMRecordError::UnsupportedOperation(e.to_string()))
    }
}
struct PolicyFilters {
    adapter: WgsFilter,
    mapq: WgsFilter,
    dupe: WgsFilter,
    pair: WgsPairFilter,
}
impl PolicyFilters {
    fn new(mq: i32) -> NativeResult<Self> {
        Ok(Self {
            adapter: Rc::new(RefCell::new(CountingAdapterFilter::new()?)),
            mapq: Rc::new(RefCell::new(CountingMapQFilter::new(mq))),
            dupe: Rc::new(RefCell::new(CountingDuplicateFilter::default())),
            pair: Rc::new(RefCell::new(CountingPairedFilter::default())),
        })
    }
    fn ordered<'a>(&self, count_unpaired: bool) -> Vec<Box<dyn SamRecordFilter + 'a>> {
        let mut out: Vec<Box<dyn SamRecordFilter + 'a>> = vec![
            Box::new(SecondaryAlignmentFilter::new()),
            Box::new(Counted(self.adapter.clone())),
            Box::new(Counted(self.mapq.clone())),
            Box::new(Counted(self.dupe.clone())),
        ];
        if !count_unpaired {
            out.push(Box::new(Counted(self.pair.clone())))
        }
        out
    }
}
#[allow(non_snake_case)]
impl CollectWgsMetrics {
    pub const DEFAULT_ALLELE_FRACTIONS: [f64; 9] =
        [0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5];
    pub fn requiresReference() -> bool {
        true
    }
    pub fn makeIntervalArgumentCollection() -> CollectWgsMetricsIntervalArgumentCollection {
        CollectWgsMetricsIntervalArgumentCollection::default()
    }
    pub fn getSamReader(&mut self) -> NativeResult<FactorySamReader<'static>> {
        let reader = SamReaderFactory::makeDefault()
            .referenceSequenceNullable(
                crate::helpers::hts_records::absolute_reference(
                    self.REFERENCE_SEQUENCE.as_deref(),
                )?
                .as_deref(),
            )?
            .open(self.INPUT.as_ref().ok_or("Missing required INPUT")?)?;
        self.header = Some(
            reader
                .getFileHeader()
                .ok_or("File reader is closed")?
                .tryClone()?,
        );
        Ok(reader)
    }
    pub fn getSamFileHeader(&self) -> JResult<&SAMFileHeader> {
        self.header.as_ref().ok_or_else(|| {
            error(
                "java.lang.IllegalStateException",
                "getSamFileHeader() was called but this.header is null",
            )
        })
    }
    pub fn getIntervalsToExamine(&self) -> NativeResult<IntervalList> {
        if let Some(file) = &self.INTERVALS {
            IOUtil::assertFileIsReadable(file)?;
            return Ok(IntervalList::fromFile(file)?);
        }
        let header = self.getSamFileHeader()?;
        let mut list = IntervalList::new(header.tryClone()?);
        for rec in header.getSequenceDictionary().getSequences() {
            list.add(Interval::new(
                rec.getSequenceName(),
                1,
                rec.getSequenceLength(),
            ))?
        }
        Ok(list)
    }
    pub fn getLocusIterator<'a>(
        &self,
        input: &'a mut FactorySamReader<'static>,
        intervals: Option<&'a IntervalList>,
    ) -> NativeResult<WgsIterator<'a>> {
        let indexed = input.hasIndex();
        if self.USE_FAST_ALGORITHM {
            return Ok(WgsIterator::Fast(EdgeReadIterator::withOptions(
                input, intervals, indexed,
            )?));
        }
        let counter = WgsReadCounter::new(self.MINIMUM_BASE_QUALITY, self.COVERAGE_CAP);
        let mut iter = CountingLocusIterator::withCounter(input, intervals, indexed, counter)?;
        iter.setMaxReadsToAccumulatePerLocus(self.LOCUS_ACCUMULATION_CAP)?;
        iter.setEmitUncoveredLoci(true)?;
        iter.setQualityScoreCutoff(0)?;
        Ok(WgsIterator::Ordinary(iter))
    }
    pub fn getWgsMetricsProcessor<'a, L: Locus + Locatable>(
        progress: &'a mut dyn WgsProgress,
        walker: &'a mut dyn WgsReferences,
        iterator: &'a mut dyn WgsLoci<Locus = L>,
        collector: &'a mut dyn WgsCollector<L>,
    ) -> WgsMetricsProcessorImpl<'a, L> {
        WgsMetricsProcessorImpl::new(
            Some(iterator),
            Some(walker),
            Some(collector),
            Some(progress),
        )
    }

    pub fn doWork(self, command: &str, started: SystemTime) -> NativeResult<i32> {
        Self::run_policy(Rc::new(RefCell::new(self)), None, None, command, started)
    }
    pub(super) fn run_policy(
        policy: WgsPolicy,
        cached: Option<FactorySamReader<'static>>,
        extension: Option<&mut WgsMetricsWithNonZeroCoverageCollector>,
        command: &str,
        started: SystemTime,
    ) -> NativeResult<i32> {
        let mut cfg = policy.borrow_mut();
        IOUtil::assertFileIsReadableNullable(cfg.INPUT.as_deref())?;
        IOUtil::assertFileIsWritableNullable(cfg.OUTPUT.as_deref())?;
        IOUtil::assertFileIsReadableNullable(cfg.REFERENCE_SEQUENCE.as_deref())?;
        cfg.INTERVALS = cfg
            .intervalArgumentCollection
            .getIntervalFile()
            .map(Path::to_owned);
        if let Some(p) = &cfg.INTERVALS {
            IOUtil::assertFileIsReadable(p)?;
        }
        if let Some(p) = &cfg.THEORETICAL_SENSITIVITY_OUTPUT {
            IOUtil::assertFileIsWritable(p)?;
        }
        if cfg.LOCUS_ACCUMULATION_CAP < cfg.COVERAGE_CAP {
            cfg.log.warn([format!(
                "Setting the LOCUS_ACCUMULATION_CAP to be equal to the COVERAGE_CAP ({}) because it should not be lower",
                cfg.COVERAGE_CAP
            )]);
            cfg.LOCUS_ACCUMULATION_CAP = cfg.COVERAGE_CAP;
        }
        let progress = ProgressLogger::withNames(cfg.log.clone(), 10_000_000, "Processed", "loci")?;
        let mut progress = PositionLogger::new(progress.withoutLog());
        let reference = cfg
            .REFERENCE_SEQUENCE
            .clone()
            .ok_or("Missing required REFERENCE_SEQUENCE")?;
        let mut walker = ReferenceSequenceFileWalker::fromFile(IOUtil::absolutePath(&reference)?)?;
        let mut input = match cached {
            Some(r) => r,
            None => cfg.getSamReader()?,
        };
        let list = cfg
            .INTERVALS
            .as_ref()
            .map(IntervalList::fromFile)
            .transpose()?;
        let batch = ruhtsjdk::htsjdk::samtools::util::parallelism::threads() > 1
            && input.is_bam()
            && input.underlyingReader().getValidationStringency()
                != ruhtsjdk::htsjdk::samtools::ValidationStringency::LENIENT;
        let mut it = cfg.getLocusIterator(&mut input, list.as_ref())?;
        let dict = cfg.getSamFileHeader()?.getSequenceDictionary();
        if !dict.isEmpty() {
            let file = absolute_path(cfg.INPUT.as_ref().ok_or("Missing required INPUT")?);
            let reference = absolute_path(&reference);
            SequenceDictionaryUtils::assertSequenceDictionariesEqual(
                Some(dict),
                &file.to_string_lossy(),
                walker.getSequenceDictionary()?,
                &reference.to_string_lossy(),
            )?;
        }
        let filters = PolicyFilters::new(cfg.MINIMUM_MAPPING_QUALITY)?;
        let ordered = filters.ordered(cfg.COUNT_UNPAIRED);
        match &mut it {
            WgsIterator::Ordinary(i) => {
                i.setSamFilters(Some(ordered));
                i.setMappingQualityScoreCutoff(0);
                i.setIncludeNonPfReads(false);
            }
            WgsIterator::Fast(i) => {
                i.setSamFilters(Some(ordered));
                i.setMappingQualityScoreCutoff(0);
                i.setIncludeNonPfReads(false);
            }
        }
        let intervals = Rc::new(RefCell::new(cfg.getIntervalsToExamine()?));
        let cap = cfg.COVERAGE_CAP;
        let bq = cfg.INCLUDE_BQ_HISTOGRAM;

        let batch_edges = batch && cfg.STOP_AFTER <= 0 && (1..=1000000).contains(&cfg.READ_LENGTH);
        drop(cfg);
        let file: WgsMetricFile = Rc::new(RefCell::new(metrics_file(command, started)?));
        let mut original;
        let base = match extension {
            Some(c) => {
                match &mut it {
                    WgsIterator::Ordinary(i) => {
                        if batch {
                            crate::helpers::wgs_threads::start(
                                i.counter_mut(),
                                &mut c.ordinary.base,
                            );
                        }
                        Self::process(&mut progress, &mut walker, i, c, file.clone(), bq, filters)?
                    }
                    WgsIterator::Fast(i) => {
                        Self::process(&mut progress, &mut walker, i, c, file.clone(), bq, filters)?
                    }
                }
                &c.ordinary.base
            }
            None => {
                original = Self::getCollector(policy.clone(), cap, Some(intervals))?;
                match (&mut it, &mut original) {
                    (WgsIterator::Ordinary(i), Collector::Ordinary(c)) => {
                        if batch {
                            crate::helpers::wgs_threads::start(i.counter_mut(), &mut c.base);
                        }
                        Self::process(&mut progress, &mut walker, i, c, file.clone(), bq, filters)?;
                        &c.base
                    }
                    (WgsIterator::Fast(i), Collector::Fast(c)) => {
                        if batch_edges {
                            c.start_batches();
                        }
                        Self::process(&mut progress, &mut walker, i, c, file.clone(), bq, filters)?;
                        &c.base
                    }
                    _ => {
                        unreachable!("the iterator and collector share one USE_FAST_ALGORITHM flag")
                    }
                }
            }
        };
        let policy = policy.borrow();
        file.borrow()
            .writeFile(policy.OUTPUT.as_ref().ok_or("Missing required OUTPUT")?)?;
        if let Some(path) = &policy.THEORETICAL_SENSITIVITY_OUTPUT {
            let mut output = metrics_file(command, started)?;
            crate::helpers::lifecycle::log(CLASS).info([format!(
                "Calculating theoretical sentitivity at {} allele fractions.",
                policy.ALLELE_FRACTION.len()
            )]);
            let rows = TheoreticalSensitivity::calculateSensitivities(
                policy.SAMPLE_SIZE,
                &base.getUnfilteredDepthHistogram(),
                &base.getUnfilteredBaseQHistogram(),
                &policy.ALLELE_FRACTION,
            )?;
            for row in rows {
                output.addMetric(row.to_metric_base())
            }
            output
                .writeFile(path)
                .map_err(|e| exceptions::metrics_file(path, e))?;
        }
        Ok(0)
    }

    // Keep the concrete iterator and collector visible inside the per-locus loop.
    #[inline(always)]
    fn process<L: Locus + Locatable>(
        progress: &mut dyn WgsProgress,
        walker: &mut dyn WgsReferences,
        iterator: &mut dyn WgsLoci<Locus = L>,
        collector: &mut dyn WgsCollector<L>,
        file: WgsMetricFile,
        bq: bool,
        filters: PolicyFilters,
    ) -> NativeResult<()> {
        let mut processor = Self::getWgsMetricsProcessor(progress, walker, iterator, collector);
        processor.processFile()?;
        processor.addToMetricsFile(
            Some(file),
            bq,
            Some(filters.dupe),
            Some(filters.adapter),
            Some(filters.mapq),
            Some(filters.pair),
        )?;
        Ok(())
    }
}
