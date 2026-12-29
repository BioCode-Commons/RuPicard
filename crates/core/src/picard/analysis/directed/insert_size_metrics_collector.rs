//! Port of `picard/analysis/directed/InsertSizeMetricsCollector.java` (owner: T10).

#![allow(non_snake_case)]
use crate::helpers::exceptions::{Outcome, library_error, record_error};
use ruhtsjdk::htsjdk::samtools::{PairOrientation, SAMRecord, SamPairUtil, util::Histogram};

#[derive(Default)]
struct Stats {
    median: f64,
    mode: f64,
    mad: f64,
    min: i32,
    max: i32,
    widths: [i32; 11],
}
impl Stats {
    // Equivalence: EQP-INSERT-WIDTHS
    fn measure(h: &Histogram<i32>, count: f64) -> Result<Self, String> {
        let median = h.getMedian()?;
        let min = h.getMin()?;
        let max = h.getMax()?;
        let mut widths = [0; 11];
        let (mut low, mut high) = (median, median);
        let mut covered = 0.;
        let limits = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99];
        while low >= min - 1. || high <= max + 1. {
            if let Some(bin) = h.get(&(low as i32)) {
                covered += bin.getValue();
            }
            if low != high
                && let Some(bin) = h.get(&(high as i32))
            {
                covered += bin.getValue();
            }
            let fraction = covered / count;
            let distance = ((high - low) as i32).wrapping_add(1);
            for (slot, limit) in widths.iter_mut().zip(limits) {
                if *slot == 0 && fraction >= limit {
                    *slot = distance;
                }
            }
            // Java goes on to the end of the histogram. In the step that sets the last width the
            // fraction is at least 0.99, hence at least every limit, so each width that is still 0
            // gets `distance` in the same step. `distance` is not 0, because `high` is not below
            // `low`. So all widths are set now, and no later step changes one.
            if widths[10] != 0 {
                break;
            }
            low -= 1.;
            high += 1.;
        }
        Ok(Self {
            median,
            mode: h.getMode()?,
            mad: h.getMedianAbsoluteDeviation()?,
            min: min as i32,
            max: max as i32,
            widths,
        })
    }
}

use crate::picard::{
    analysis::{
        insert_size_metrics::InsertSizeMetrics, metric_accumulation_level::MetricAccumulationLevel,
    },
    metrics::{
        multi_level_collector::{ChildRef, CollectorFactory, MultiLevelCollector},
        multilevel_metrics::MetricBean,
        per_unit_metric_collector::PerUnitMetricCollector,
        sam_record_and_reference::{RecordRef, ReferenceRef},
    },
};
use ruhtsjdk::htsjdk::samtools::{
    SAMReadGroupRecord, metrics::MetricsFile, reference::ReferenceSequence,
};
use rupicard_jdk::java::lang::throwable::JavaException;
use std::{cell::RefCell, rc::Rc};

pub(crate) fn histogram_error(message: String) -> JavaException {
    JavaException {
        class: if message.starts_with("Cannot ") {
            "java.lang.NullPointerException"
        } else {
            "java.lang.IllegalArgumentException"
        },
        message: Some(message.into()),
    }
}
pub struct InsertSizeCollectorArgs {
    insertSize: i32,
    po: PairOrientation,
}
impl InsertSizeCollectorArgs {
    pub fn new(insertSize: i32, po: PairOrientation) -> Self {
        Self { insertSize, po }
    }
    pub fn getInsertSize(&self) -> i32 {
        self.insertSize
    }
    pub fn getPairOrientation(&self) -> PairOrientation {
        self.po
    }
}
#[derive(Clone, Copy)]
pub struct InsertSizeFactory {
    minimumPct: f64,
    histogramWidth: Option<i32>,
    minHistogramWidth: Option<i32>,
    deviations: f64,
}
pub struct InsertSizeMetricsCollector {
    pub levels: MultiLevelCollector<InsertSizeFactory>,
    includeDuplicates: bool,
}
impl InsertSizeMetricsCollector {
    pub fn new(
        accumulationLevels: &[MetricAccumulationLevel],
        samRgRecords: &[SAMReadGroupRecord],
        minimumPct: f64,
        histogramWidth: Option<i32>,
        minHistogramWidth: Option<i32>,
        deviations: f64,
        includeDuplicates: bool,
    ) -> Outcome<Self> {
        let mut levels = MultiLevelCollector::new(InsertSizeFactory {
            minimumPct,
            histogramWidth,
            minHistogramWidth,
            deviations,
        });
        let groups = samRgRecords.iter().cloned().map(Some).collect::<Vec<_>>();
        levels.setup(Some(accumulationLevels), Some(&groups))?;
        Ok(Self {
            levels,
            includeDuplicates,
        })
    }
    pub fn makeArg(
        samRecord: &SAMRecord,
        _refSeq: Option<&ReferenceSequence>,
    ) -> Outcome<InsertSizeCollectorArgs> {
        let insertSize = samRecord.getInferredInsertSize().wrapping_abs();
        let orientation = SamPairUtil::getPairOrientation(samRecord).map_err(library_error)?;
        Ok(InsertSizeCollectorArgs::new(insertSize, orientation))
    }
    pub fn makeChildCollector(
        factory: InsertSizeFactory,
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
    ) -> PerUnitInsertSizeMetricsCollector {
        PerUnitInsertSizeMetricsCollector::new(factory, sample, library, readGroup)
    }
    pub fn acceptRecord(
        &mut self,
        record: &SAMRecord,
        _refSeq: Option<&ReferenceSequence>,
    ) -> Outcome<()> {
        let Some(args) = Self::observation(record, self.includeDuplicates)? else {
            return Ok(());
        };
        self.levels
            .accept_borrowed(record, |unit| unit.acceptRecord(&args))
    }
    pub(crate) fn observation(
        record: &SAMRecord,
        include: bool,
    ) -> Outcome<Option<InsertSizeCollectorArgs>> {
        if !record.getReadPairedFlag()
            || record.getReadUnmappedFlag()
            || record.getMateUnmappedFlag().map_err(record_error)?
            || record.getFirstOfPairFlag().map_err(record_error)?
            || record.isSecondaryOrSupplementary()
            || (record.getDuplicateReadFlag() && !include)
            || record.getInferredInsertSize() == 0
            || record.getReferenceName() != record.getMateReferenceName()
        {
            return Ok(None);
        }
        Self::makeArg(record, None).map(Some)
    }
}
impl CollectorFactory for InsertSizeFactory {
    type Arg = InsertSizeCollectorArgs;
    type Child = PerUnitInsertSizeMetricsCollector;
    fn makeArg(
        &mut self,
        record: Option<RecordRef>,
        _reference: Option<ReferenceRef>,
    ) -> Outcome<Self::Arg> {
        let record=record.ok_or_else(||histogram_error(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getInferredInsertSize()" because "samRecord" is null"#.into()))?;
        InsertSizeMetricsCollector::makeArg(&record.borrow(), None)
    }
    fn makeChildCollector(
        &mut self,
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
    ) -> Outcome<Option<ChildRef<Self::Child>>> {
        Ok(Some(Rc::new(RefCell::new(
            InsertSizeMetricsCollector::makeChildCollector(*self, sample, library, readGroup),
        ))))
    }
}

pub struct PerUnitInsertSizeMetricsCollector {
    factory: InsertSizeFactory,
    histograms: [Histogram<i32>; 3],
    sample: Option<String>,
    library: Option<String>,
    readGroup: Option<String>,
    totalInserts: f64,
}
impl PerUnitInsertSizeMetricsCollector {
    pub fn new(
        factory: InsertSizeFactory,
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
    ) -> Self {
        let prefix = readGroup.or(library).or(sample).unwrap_or("All_Reads");
        let histograms = ["fr_count", "rf_count", "tandem_count"]
            .map(|label| Histogram::withLabels("insert_size", format!("{prefix}.{label}")));
        Self {
            factory,
            histograms,
            sample: sample.map(str::to_owned),
            library: library.map(str::to_owned),
            readGroup: readGroup.map(str::to_owned),
            totalInserts: 0.0,
        }
    }
    pub fn getTotalInserts(&self) -> f64 {
        self.totalInserts
    }
    fn getWidthToTrimTo(&self, metrics: &InsertSizeMetrics) -> i32 {
        self.factory.histogramWidth.unwrap_or_else(|| {
            let calculated = (metrics.MEDIAN_INSERT_SIZE
                + self.factory.deviations * metrics.MEDIAN_ABSOLUTE_DEVIATION)
                as i32;
            self.factory
                .minHistogramWidth
                .map_or(calculated, |w| w.max(calculated))
        })
    }
}
impl PerUnitMetricCollector<InsertSizeCollectorArgs> for PerUnitInsertSizeMetricsCollector {
    type File = MetricsFile<i32>;
    fn acceptRecord(&mut self, args: &InsertSizeCollectorArgs) -> Outcome<()> {
        self.histograms[args.getPairOrientation().ordinal() as usize]
            .increment(args.getInsertSize());
        Ok(())
    }
    fn finish(&mut self) -> Outcome<()> {
        Ok(())
    }
    fn addMetricsToFile(&mut self, mut file: Option<&mut Self::File>) -> Outcome<()> {
        for h in &self.histograms {
            self.totalInserts += h.getCount();
        }
        if self.totalInserts == 0.0 {
            return Ok(());
        }
        // EnumMap iteration is FR, RF, TANDEM, independent of insertion order.
        for &orientation in PairOrientation::values() {
            let index = orientation.ordinal() as usize;
            let histogram = &self.histograms[index];
            let total = histogram.getCount();
            let cutoff = self.totalInserts * self.factory.minimumPct;
            if total < cutoff || cutoff.is_nan() {
                continue;
            }
            let mut metrics = InsertSizeMetrics::new();
            metrics.SAMPLE = self.sample.clone();
            metrics.LIBRARY = self.library.clone();
            metrics.READ_GROUP = self.readGroup.clone();
            metrics.PAIR_ORIENTATION = Some(orientation);
            if !histogram.isEmpty() {
                let stats = Stats::measure(histogram, total).map_err(histogram_error)?;
                metrics.READ_PAIRS = total as i64;
                metrics.MAX_INSERT_SIZE = stats.max;
                metrics.MIN_INSERT_SIZE = stats.min;
                metrics.MEDIAN_INSERT_SIZE = stats.median;
                metrics.MODE_INSERT_SIZE = stats.mode;
                metrics.MEDIAN_ABSOLUTE_DEVIATION = stats.mad;
                [
                    metrics.WIDTH_OF_10_PERCENT,
                    metrics.WIDTH_OF_20_PERCENT,
                    metrics.WIDTH_OF_30_PERCENT,
                    metrics.WIDTH_OF_40_PERCENT,
                    metrics.WIDTH_OF_50_PERCENT,
                    metrics.WIDTH_OF_60_PERCENT,
                    metrics.WIDTH_OF_70_PERCENT,
                    metrics.WIDTH_OF_80_PERCENT,
                    metrics.WIDTH_OF_90_PERCENT,
                    metrics.WIDTH_OF_95_PERCENT,
                    metrics.WIDTH_OF_99_PERCENT,
                ] = stats.widths;
            }
            // The upstream method trims its own histogram, after computing widths.
            let width = self.getWidthToTrimTo(&metrics);
            let trimmed = &mut self.histograms[index];
            trimmed.trimByWidth(width).map_err(histogram_error)?;
            if !trimmed.isEmpty() {
                metrics.MEAN_INSERT_SIZE = trimmed.getMean().map_err(histogram_error)?;
                metrics.STANDARD_DEVIATION =
                    trimmed.getStandardDeviation().map_err(histogram_error)?;
            }
            let file=file.as_deref_mut().ok_or_else(||histogram_error(r#"Cannot invoke "htsjdk.samtools.metrics.MetricsFile.addHistogram(htsjdk.samtools.util.Histogram)" because "file" is null"#.into()))?;
            file.addHistogram(Histogram::copyOf(trimmed));
            file.addMetric(metrics.to_metric_base());
        }
        Ok(())
    }
}

#[cfg(test)]
#[test]
fn leaving_the_loop_early_keeps_all_widths() {
    // The loop of the Java method, which goes on to the end of the histogram.
    let whole = |h: &Histogram<i32>, count: f64| {
        let limits = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99];
        let (min, max) = (h.getMin().unwrap(), h.getMax().unwrap());
        let mut widths = [0; 11];
        let mut low = h.getMedian().unwrap();
        let (mut high, mut covered) = (low, 0.);
        while low >= min - 1. || high <= max + 1. {
            covered += h.get(&(low as i32)).map_or(0., |b| b.getValue());
            if low != high {
                covered += h.get(&(high as i32)).map_or(0., |b| b.getValue());
            }
            for (slot, limit) in widths.iter_mut().zip(limits) {
                if *slot == 0 && covered / count >= limit {
                    *slot = ((high - low) as i32).wrapping_add(1);
                }
            }
            low -= 1.;
            high += 1.;
        }
        widths
    };
    let mut state = 11u32;
    let mut random = |n: u32| {
        state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        (state >> 8) % n
    };
    for round in 0..400 {
        let mut h = Histogram::<i32>::new();
        for _ in 0..=random(40) {
            let width = [1, 5, 300, 20_000][round % 4];
            h.incrementBy(random(width) as i32, f64::from(1 + random(1000)));
        }
        let count = h.getCount();
        let stats = Stats::measure(&h, count).unwrap();
        assert_eq!(stats.widths, whole(&h, count));
        assert!(stats.widths.iter().all(|&w| w > 0));
    }
}

/// Observed with Picard: the exception has no text.
#[test]
fn a_cigar_beyond_the_end_of_a_record_fails() {
    use ruhtsjdk::htsjdk::samtools::{BAMRecordCodec, SAMFileHeader, SAMSequenceRecord};
    let mut header = SAMFileHeader::new();
    let sequence = SAMSequenceRecord::new("c", 60).unwrap();
    header.addSequence(sequence).unwrap();
    let header = std::sync::Arc::new(header);
    let mut record = SAMRecord::new(Some(header.clone()));
    record.setReadName("r");
    record.setFlags(0x93);
    record.setReferenceIndex(0).unwrap();
    record.setMateReferenceIndex(0).unwrap();
    record.setAlignmentStart(30);
    record.setMateAlignmentStart(10);
    record.setInferredInsertSize(-24);
    let mut bytes = Vec::new();
    let mut codec = BAMRecordCodec::new(header.clone());
    codec.encodeTo(&mut record, &mut bytes).unwrap();
    // The number of operators.
    bytes[4 + 12] = 40;
    let record = BAMRecordCodec::decode_spill(&mut &bytes[..], &header).unwrap();
    let levels = [MetricAccumulationLevel::ALL_READS];
    let mut collector =
        InsertSizeMetricsCollector::new(&levels, &[], 0.05, None, None, 10., false).unwrap();
    let error = collector.acceptRecord(&record.unwrap(), None).unwrap_err();
    assert_eq!(error.class(), "java.lang.IndexOutOfBoundsException");
    assert!(error.getMessage().is_none());
}
