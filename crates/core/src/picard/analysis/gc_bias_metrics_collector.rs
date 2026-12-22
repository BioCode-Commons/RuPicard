//! Port of `picard/analysis/GcBiasMetricsCollector.java` (owner: T12).

#![allow(non_snake_case)]
use super::{
    gc_bias_detail_metrics::GcBiasDetailMetrics, gc_bias_summary_metrics::GcBiasSummaryMetrics,
    gc_bias_utils::GcBiasUtils, metric_accumulation_level::MetricAccumulationLevel,
};
use crate::picard::metrics::{
    gc_bias_metrics::GcBiasMetrics,
    multi_level_collector::{ChildRef, CollectorFactory, MultiLevelCollector},
    multilevel_metrics::{MetricBean, MultilevelMetrics},
    per_unit_metric_collector::PerUnitMetricCollector,
    sam_record_and_reference::{RecordRef, ReferenceRef},
};
use ruhtsjdk::htsjdk::samtools::{
    SAMReadGroupRecord, SAMRecordError,
    util::{QualityUtil, StringUtil},
};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, util::SequenceUtil};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{cell::RefCell, collections::BTreeMap, rc::Rc};

const BINS: usize = 101;
fn null(message: &'static str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(message.into()),
    }
}
fn array_bounds(index: i32, len: usize) -> JavaException {
    JavaException {
        class: "java.lang.ArrayIndexOutOfBoundsException",
        message: Some(format!("Index {index} out of bounds for length {len}").into()),
    }
}
fn record_error(e: SAMRecordError) -> JavaException {
    JavaException {
        class: e.className(),
        message: e.getMessageOrNull().map(Into::into),
    }
}
pub struct GcBiasCollectorArgs {
    rec: Option<RecordRef>,
    reference: Option<ReferenceRef>,
}
impl GcBiasCollectorArgs {
    pub fn new(rec: Option<RecordRef>, reference: Option<ReferenceRef>) -> Self {
        Self { rec, reference }
    }
    pub fn getRec(&self) -> Option<RecordRef> {
        self.rec.clone()
    }
    pub fn getRef(&self) -> Option<ReferenceRef> {
        self.reference.clone()
    }
}

pub struct GcObject {
    totalClusters: i64,
    totalAlignedReads: i64,
    readsByGc: [i32; BINS],
    basesByGc: [i64; BINS],
    errorsByGc: [i64; BINS],
    group: Option<&'static str>,
}
impl Default for GcObject {
    fn default() -> Self {
        Self {
            totalClusters: 0,
            totalAlignedReads: 0,
            readsByGc: [0; BINS],
            basesByGc: [0; BINS],
            errorsByGc: [0; BINS],
            group: None,
        }
    }
}
type GcData = BTreeMap<String, GcObject>;

pub struct GcState {
    scanWindowSize: i32,
    bisulfite: bool,
    windowsByGc: Vec<i32>,
    ignoreDuplicates: bool,
    gc: Option<Vec<i8>>,
    referenceIndex: i32,
    refBases: Option<ReferenceRef>,
}
pub struct GcFactory(Rc<RefCell<GcState>>);
pub struct GcBiasMetricsCollector {
    pub levels: MultiLevelCollector<GcFactory>,
}
impl GcBiasMetricsCollector {
    pub fn new(
        accumulationLevels: &[MetricAccumulationLevel],
        windowsByGc: Vec<i32>,
        samRgRecords: &[SAMReadGroupRecord],
        scanWindowSize: i32,
        bisulfite: bool,
    ) -> JResult<Self> {
        Self::newWithDuplicates(
            accumulationLevels,
            windowsByGc,
            samRgRecords,
            scanWindowSize,
            bisulfite,
            false,
        )
    }
    pub fn newWithDuplicates(
        accumulationLevels: &[MetricAccumulationLevel],
        windowsByGc: Vec<i32>,
        samRgRecords: &[SAMReadGroupRecord],
        scanWindowSize: i32,
        bisulfite: bool,
        ignoreDuplicates: bool,
    ) -> JResult<Self> {
        let state = GcState {
            scanWindowSize,
            bisulfite,
            windowsByGc,
            ignoreDuplicates,
            gc: None,
            referenceIndex: -1,
            refBases: None,
        };
        let mut levels = MultiLevelCollector::new(GcFactory(Rc::new(RefCell::new(state))));
        let groups = samRgRecords.iter().cloned().map(Some).collect::<Vec<_>>();
        levels.setup(Some(accumulationLevels), Some(&groups))?;
        Ok(Self { levels })
    }
    pub fn makeArg(rec: Option<RecordRef>, reference: Option<ReferenceRef>) -> GcBiasCollectorArgs {
        GcBiasCollectorArgs::new(rec, reference)
    }
    pub fn makeChildCollector(
        state: Rc<RefCell<GcState>>,
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
    ) -> PerUnitGcBiasMetricsCollector {
        PerUnitGcBiasMetricsCollector::new(state, sample, library, readGroup)
    }
    fn calculateGcNormCoverage(
        state: &GcState,
        meanReadsPerWindow: f64,
        readsByGc: &[i32],
        start: usize,
        end: usize,
    ) -> JResult<f64> {
        let mut windowsTotal = 0i32;
        let mut sum = 0.0;
        for i in start..=end {
            let windows = *state
                .windowsByGc
                .get(i)
                .ok_or_else(|| array_bounds(i as i32, state.windowsByGc.len()))?;
            if windows != 0 {
                sum += f64::from(
                    *readsByGc
                        .get(i)
                        .ok_or_else(|| array_bounds(i as i32, readsByGc.len()))?,
                );
                windowsTotal = windowsTotal.wrapping_add(windows);
            }
        }
        Ok(if windowsTotal == 0 {
            0.0
        } else {
            sum / (f64::from(windowsTotal) * meanReadsPerWindow)
        })
    }
    fn calculateDropoutMetrics(
        details: &[GcBiasDetailMetrics],
        summary: &mut GcBiasSummaryMetrics,
    ) {
        let mut totalReads = 0.0;
        let mut totalWindows = 0.0;
        for d in details {
            totalReads += d.READ_STARTS as f64;
            totalWindows += f64::from(d.WINDOWS);
        }
        let mut at = 0.0;
        let mut gc = 0.0;
        for d in details {
            let relativeReads = d.READ_STARTS as f64 / totalReads;
            let relativeWindows = f64::from(d.WINDOWS) / totalWindows;
            let dropout = (relativeWindows - relativeReads) * 100.0;
            if dropout > 0.0 {
                if d.GC <= 50 {
                    at += dropout
                } else {
                    gc += dropout
                }
            }
        }
        summary.AT_DROPOUT = at;
        summary.GC_DROPOUT = gc;
    }
    fn addRead(
        state: &GcState,
        gcObj: &mut GcObject,
        rec: &SAMRecord,
        group: &'static str,
        gc: &[i8],
        refBases: &[u8],
    ) -> JResult<()> {
        if !rec.getReadPairedFlag() || rec.getFirstOfPairFlag().map_err(record_error)? {
            gcObj.totalClusters += 1;
        }
        let pos = if rec.getReadNegativeStrandFlag() {
            rec.getAlignmentEnd()
                .map_err(record_error)?
                .wrapping_sub(state.scanWindowSize)
        } else {
            rec.getAlignmentStart()
        };
        gcObj.totalAlignedReads += 1;
        if pos > 0 {
            let bin = *gc
                .get(pos as usize)
                .ok_or_else(|| array_bounds(pos, gc.len()))?;
            if bin >= 0 {
                let i = bin as usize;
                let count = gcObj
                    .readsByGc
                    .get_mut(i)
                    .ok_or_else(|| array_bounds(i32::from(bin), BINS))?;
                *count = count.wrapping_add(1);
                gcObj.basesByGc[i] += i64::from(rec.getReadLength());
                let n = SequenceUtil::countMismatchesWithBisulfite(rec, refBases, state.bisulfite)
                    .map_err(|e| JavaException {
                        class: e.className(),
                        message: Some(e.getMessage().into()),
                    })?;
                let cigar = rec.getCigar().map_err(record_error)?;
                gcObj.errorsByGc[i] += i64::from(
                    n.wrapping_add(SequenceUtil::countInsertedBases(cigar))
                        .wrapping_add(SequenceUtil::countDeletedBases(cigar)),
                );
            }
        }
        if gcObj.group.is_none() {
            gcObj.group = Some(group)
        }
        Ok(())
    }
}

impl CollectorFactory for GcFactory {
    type Arg = GcBiasCollectorArgs;
    type Child = PerUnitGcBiasMetricsCollector;
    fn makeArg(
        &mut self,
        record: Option<RecordRef>,
        reference: Option<ReferenceRef>,
    ) -> JResult<Self::Arg> {
        Ok(GcBiasMetricsCollector::makeArg(record, reference))
    }
    fn makeChildCollector(
        &mut self,
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
    ) -> JResult<Option<ChildRef<Self::Child>>> {
        Ok(Some(Rc::new(RefCell::new(
            GcBiasMetricsCollector::makeChildCollector(self.0.clone(), sample, library, readGroup),
        ))))
    }
}

pub struct PerUnitGcBiasMetricsCollector {
    state: Rc<RefCell<GcState>>,
    gcData: GcData,
    gcDataNonDups: Option<GcData>,
    prefix: String,
    group: &'static str,
    logCounter: i32,
}
impl PerUnitGcBiasMetricsCollector {
    pub fn new(
        state: Rc<RefCell<GcState>>,
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
    ) -> Self {
        let (label, group) = if let Some(s) = readGroup {
            (s, "Read Group")
        } else if let Some(s) = library {
            (s, "Library")
        } else if let Some(s) = sample {
            (s, "Sample")
        } else {
            ("All_Reads", "All Reads")
        };
        let gcData = Self::prepareGcData(label);
        let gcDataNonDups = state
            .borrow()
            .ignoreDuplicates
            .then(|| Self::prepareGcData(label));
        Self {
            state,
            gcData,
            gcDataNonDups,
            prefix: label.into(),
            group,
            logCounter: 0,
        }
    }
    fn prepareGcData(prefix: &str) -> GcData {
        GcData::from([(prefix.to_owned(), GcObject::default())])
    }
    fn updateTotalClusters(rec: &SAMRecord, gcData: &mut GcData) -> JResult<()> {
        for obj in gcData.values_mut() {
            if !rec.getReadPairedFlag() || rec.getFirstOfPairFlag().map_err(record_error)? {
                obj.totalClusters += 1
            }
        }
        Ok(())
    }
    fn addReadToGcData(
        state: &GcState,
        rec: &SAMRecord,
        gcData: &mut GcData,
        prefix: &str,
        group: &'static str,
    ) -> JResult<()> {
        let gc = state
            .gc
            .as_deref()
            .ok_or_else(|| null("Missing GC window cache"))?;
        let reference = state
            .refBases
            .as_ref()
            .ok_or_else(|| null("Missing reference bases"))?
            .borrow();
        let obj = gcData
            .get_mut(prefix)
            .ok_or_else(|| null("Missing GC group"))?;
        GcBiasMetricsCollector::addRead(state, obj, rec, group, gc, reference.getBases())
    }
    fn sum(values: &[i32]) -> f64 {
        values.iter().fold(0.0, |sum, &v| sum + f64::from(v))
    }
    fn addGcDataToFile(
        &self,
        mut file: Option<&mut Vec<GcBiasMetrics>>,
        gcData: &GcData,
        includeDuplicates: bool,
    ) -> JResult<()> {
        let state = self.state.borrow();
        for (name, obj) in gcData {
            let totalWindows = Self::sum(&state.windowsByGc);
            let totalReads = Self::sum(&obj.readsByGc);
            let mean = totalReads / totalWindows;
            if obj.totalAlignedReads <= 0 {
                continue;
            }
            let group = obj
                .group
                .ok_or_else(|| null("Missing GC accumulation level"))?;
            let mut ids = MultilevelMetrics::default();
            match group {
                "Read Group" => ids.READ_GROUP = Some(name.clone()),
                "Sample" => ids.SAMPLE = Some(name.clone()),
                "Library" => ids.LIBRARY = Some(name.clone()),
                _ => {}
            }
            let used = if includeDuplicates { "ALL" } else { "UNIQUE" };
            let mut metrics = GcBiasMetrics::new();
            let mut rows = Vec::with_capacity(BINS);
            for (i, &windows) in state.windowsByGc.iter().enumerate() {
                let mut d = GcBiasDetailMetrics::new();
                d.GC = i as i32;
                d.WINDOWS = windows;
                d.READ_STARTS = i64::from(
                    *obj.readsByGc
                        .get(i)
                        .ok_or_else(|| array_bounds(i as i32, BINS))?,
                );
                if obj.errorsByGc[i] > 0 {
                    d.MEAN_BASE_QUALITY = QualityUtil::getPhredScoreFromObsAndErrors(
                        obj.basesByGc[i] as f64,
                        obj.errorsByGc[i] as f64,
                    );
                }
                if windows != 0 {
                    d.NORMALIZED_COVERAGE = (d.READ_STARTS as f64 / f64::from(windows)) / mean;
                    d.ERROR_BAR_WIDTH = ((d.READ_STARTS as f64).sqrt() / f64::from(windows)) / mean;
                }
                d.ACCUMULATION_LEVEL = Some(group.into());
                d.multilevel = ids.clone();
                d.READS_USED = Some(used.into());
                metrics
                    .DETAILS
                    .as_ref()
                    .unwrap()
                    .borrow_mut()
                    .addMetric(d.to_metric_base());
                rows.push(d);
            }
            let mut s = GcBiasSummaryMetrics::new();
            s.multilevel = ids;
            s.READS_USED = Some(used.into());
            s.ACCUMULATION_LEVEL = Some(group.into());
            s.WINDOW_SIZE = state.scanWindowSize;
            s.TOTAL_CLUSTERS = obj.totalClusters;
            s.ALIGNED_READS = obj.totalAlignedReads;
            let rate = |start, end| {
                GcBiasMetricsCollector::calculateGcNormCoverage(
                    &state,
                    mean,
                    &obj.readsByGc,
                    start,
                    end,
                )
            };
            s.GC_NC_0_19 = rate(0, 19)?;
            s.GC_NC_20_39 = rate(20, 39)?;
            s.GC_NC_40_59 = rate(40, 59)?;
            s.GC_NC_60_79 = rate(60, 79)?;
            s.GC_NC_80_100 = rate(80, 100)?;
            GcBiasMetricsCollector::calculateDropoutMetrics(&rows, &mut s);
            metrics.SUMMARY = Some(Rc::new(RefCell::new(s)));
            file.as_deref_mut().ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.metrics.MetricsFile.addMetric(htsjdk.samtools.metrics.MetricBase)" because "file" is null"#))?.push(metrics);
        }
        Ok(())
    }
}
impl PerUnitMetricCollector<GcBiasCollectorArgs> for PerUnitGcBiasMetricsCollector {
    type File = Vec<GcBiasMetrics>;
    fn acceptRecord(&mut self, args: &GcBiasCollectorArgs) -> JResult<()> {
        let record = args.getRec().ok_or_else(|| {
            null(
                r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadBases()" because "rec" is null"#,
            )
        })?;
        let rec = record.borrow();
        // Java skips the first 100 empty reads. Later empty reads continue through the normal path.
        if self.logCounter < 100 && rec.getReadBases().unwrap_or_default().is_empty() {
            self.logCounter += 1;
            return Ok(());
        }
        if !rec.getReadUnmappedFlag() {
            let mut state = self.state.borrow_mut();
            let index = rec.getReferenceIndex().map_err(record_error)?;
            if state.referenceIndex != index || state.gc.is_none() {
                let reference=args.getRef().ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.reference.ReferenceSequence.getBases()" because "ref" is null"#))?;
                {
                    let mut seq = reference.borrow_mut();
                    let bases = seq.getBasesMut();
                    StringUtil::toUpperCaseInPlace(bases);
                    let last = (bases.len() as i32).wrapping_sub(state.scanWindowSize);
                    state.gc = Some(GcBiasUtils::calculateAllGcs(
                        bases,
                        last,
                        state.scanWindowSize,
                    )?);
                }
                state.refBases = Some(reference);
                state.referenceIndex = index;
            }
            Self::addReadToGcData(&state, &rec, &mut self.gcData, &self.prefix, self.group)?;
            if let Some(unique) = self.gcDataNonDups.as_mut()
                && !rec.getDuplicateReadFlag()
            {
                Self::addReadToGcData(&state, &rec, unique, &self.prefix, self.group)?;
            }
        } else {
            Self::updateTotalClusters(&rec, &mut self.gcData)?;
            if let Some(unique) = self.gcDataNonDups.as_mut()
                && !rec.getDuplicateReadFlag()
            {
                Self::updateTotalClusters(&rec, unique)?;
            }
        }
        Ok(())
    }
    fn finish(&mut self) -> JResult<()> {
        Ok(())
    }
    fn addMetricsToFile(&mut self, mut file: Option<&mut Self::File>) -> JResult<()> {
        self.addGcDataToFile(file.as_deref_mut(), &self.gcData, true)?;
        if let Some(unique) = &self.gcDataNonDups {
            self.addGcDataToFile(file, unique, false)?;
        }
        Ok(())
    }
}
