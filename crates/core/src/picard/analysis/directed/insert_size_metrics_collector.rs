//! Port of `picard/analysis/directed/InsertSizeMetricsCollector.java` (owner: T10).

#![allow(non_snake_case)]
// CollectMultipleMetrics still uses the Settings/Unit adapter for its internal reports.
use crate::helpers::hts_metrics2::{Groups, Labels, Report};
use ruhtsjdk::htsjdk::samtools::{
    PairOrientation, SAMRecord, SamPairError, SamPairUtil, util::Histogram,
};
use rupicard_boundary::value::Value;

pub(crate) struct Settings {
    pub minimum: f32,
    pub width: Option<i32>,
    pub min_width: Option<i32>,
    pub deviations: f64,
    pub duplicates: bool,
}

// The two insert-size collectors increment by 1.0 in encounter order.
// Index ordinary fragment lengths directly. Keep extreme lengths (and
// wrapping_abs(i32::MIN)) sparse, then use Histogram for all statistics.
#[derive(Default)]
pub(crate) struct Sizes {
    dense: Vec<f64>,
    sparse: Histogram<i32>,
}

impl Sizes {
    pub(crate) fn increment(&mut self, size: i32) {
        if !(0..4096).contains(&size) {
            self.sparse.increment(size);
            return;
        }
        let i = size as usize;
        if i >= self.dense.len() {
            self.dense.resize(i + 1, 0.);
        }
        self.dense[i] += 1.;
    }

    pub(crate) fn histogram(&self) -> Histogram<i32> {
        let mut h = self.sparse.clone();
        for (i, &count) in self.dense.iter().enumerate() {
            if count != 0. {
                h.incrementBy(i as i32, count);
            }
        }
        h
    }
}

#[derive(Default)]
pub(crate) struct Unit([Sizes; 3]);

impl Settings {
    pub fn accept(&self, groups: &mut Groups<Unit>, rec: &SAMRecord) -> Result<(), SamPairError> {
        if !rec.getReadPairedFlag()
            || rec.getReadUnmappedFlag()
            || rec.getMateUnmappedFlag()?
            || rec.getFirstOfPairFlag()?
            || rec.isSecondaryOrSupplementary()
            || (rec.getDuplicateReadFlag() && !self.duplicates)
            || rec.getInferredInsertSize() == 0
            || rec.getReferenceName() != rec.getMateReferenceName()
        {
            return Ok(());
        }
        let size = rec.getInferredInsertSize().wrapping_abs();
        let orientation = SamPairUtil::getPairOrientation(rec)?;
        groups.accept(rec, |unit| {
            unit.0[orientation.ordinal() as usize].increment(size)
        })
    }

    fn trim_width(&self, median: f64, mad: f64) -> i32 {
        self.width.unwrap_or_else(|| {
            let calculated = (median + self.deviations * mad) as i32;
            self.min_width.map_or(calculated, |w| w.max(calculated))
        })
    }
}

impl Unit {
    pub fn emit(
        &self,
        settings: &Settings,
        labels: &Labels,
        report: &mut Report,
    ) -> Result<f64, String> {
        let histograms = self.0.each_ref().map(Sizes::histogram);
        let total = histograms.iter().map(Histogram::getCount).sum::<f64>();
        if total == 0. {
            return Ok(total);
        }
        let prefix = labels
            .iter()
            .rev()
            .flatten()
            .next()
            .map(String::as_str)
            .unwrap_or("All_Reads");
        for (&orientation, h) in PairOrientation::values().iter().zip(histograms) {
            let count = h.getCount();
            if count < total * f64::from(settings.minimum) {
                continue;
            }
            // Zero cutoff emits rows for empty orientations. All widths and
            // order statistics precede trimming. Only mean and SD follow it.
            let mut stats = Stats::default();
            if !h.isEmpty() {
                stats = Stats::measure(&h, count)?;
            }
            let mut trimmed = h;
            trimmed.trimByWidth(settings.trim_width(stats.median, stats.mad))?;
            let (mean, sd) = if trimmed.isEmpty() {
                (0., 0.)
            } else {
                (trimmed.getMean()?, trimmed.getStandardDeviation()?)
            };
            let mut row = vec![
                Value::double(stats.median),
                Value::double(stats.mode),
                Value::double(stats.mad),
                Value::Int(stats.min),
                Value::Int(stats.max),
                Value::double(mean),
                Value::double(sd),
                Value::Long(count as i64),
                Value::str(orientation.name()),
            ];
            row.extend(stats.widths.map(Value::Int));
            row.extend(
                labels
                    .iter()
                    .map(|v| Value::str(v.as_deref().unwrap_or_default())),
            );
            report.rows.push(row);
            report.histograms.push((
                format!("{prefix}.{}_count", orientation.name().to_ascii_lowercase()),
                trimmed,
            ));
        }
        Ok(total)
    }
}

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
    SAMReadGroupRecord, SAMRecordError, metrics::MetricsFile, reference::ReferenceSequence,
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{cell::RefCell, rc::Rc};

fn record_error(e: SAMRecordError) -> JavaException {
    JavaException {
        class: e.className(),
        message: e.getMessageOrNull().map(Into::into),
    }
}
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
    ) -> JResult<Self> {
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
    ) -> JResult<InsertSizeCollectorArgs> {
        let insertSize = samRecord.getInferredInsertSize().wrapping_abs();
        let orientation =
            SamPairUtil::getPairOrientation(samRecord).map_err(|e| JavaException {
                class: e.className(),
                message: Some(e.getMessage().into()),
            })?;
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
    ) -> JResult<()> {
        if !record.getReadPairedFlag()
            || record.getReadUnmappedFlag()
            || record.getMateUnmappedFlag().map_err(record_error)?
            || record.getFirstOfPairFlag().map_err(record_error)?
            || record.isSecondaryOrSupplementary()
            || (record.getDuplicateReadFlag() && !self.includeDuplicates)
            || record.getInferredInsertSize() == 0
            || record.getReferenceName() != record.getMateReferenceName()
        {
            return Ok(());
        }
        // This collector never consults the reference. MultiLevelCollector keeps
        // an Rc for callback identity and reads the group for each active level.
        self.levels
            .acceptRecord(Some(Rc::new(RefCell::new(record.clone()))), None)
    }
}
impl CollectorFactory for InsertSizeFactory {
    type Arg = InsertSizeCollectorArgs;
    type Child = PerUnitInsertSizeMetricsCollector;
    fn makeArg(
        &mut self,
        record: Option<RecordRef>,
        _reference: Option<ReferenceRef>,
    ) -> JResult<Self::Arg> {
        let record=record.ok_or_else(||histogram_error(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getInferredInsertSize()" because "samRecord" is null"#.into()))?;
        InsertSizeMetricsCollector::makeArg(&record.borrow(), None)
    }
    fn makeChildCollector(
        &mut self,
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
    ) -> JResult<Option<ChildRef<Self::Child>>> {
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
    fn acceptRecord(&mut self, args: &InsertSizeCollectorArgs) -> JResult<()> {
        self.histograms[args.getPairOrientation().ordinal() as usize]
            .increment(args.getInsertSize());
        Ok(())
    }
    fn finish(&mut self) -> JResult<()> {
        Ok(())
    }
    fn addMetricsToFile(&mut self, mut file: Option<&mut Self::File>) -> JResult<()> {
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
