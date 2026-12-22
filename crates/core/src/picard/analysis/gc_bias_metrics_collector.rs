//! Port of `picard/analysis/GcBiasMetricsCollector.java` (owner: T12).

#![allow(non_snake_case)]
// The Gc adapter is private to CollectMultipleMetrics.
use super::gc_bias_utils::windows;
use crate::helpers::hts_metrics2::{Report, pair_error};
use crate::helpers::hts_metrics3::bounds;
use crate::helpers::hts_records::exception;
use crate::picard::sam::markduplicates::util::abstract_mark_duplicates_command_line_program::caps;
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord, reference::ReferenceSequenceFileFactory, util::SequenceUtil,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{functions, runtime};

const CLASS: &str = "picard.analysis.GcBiasMetricsCollector";
#[derive(Default, Clone, Copy)]
struct Bin {
    starts: i32,
    bases: i64,
    errors: i64,
}
struct Counts {
    usage: &'static str,
    clusters: i64,
    aligned: i64,
    bins: [Bin; 101],
}

impl Counts {
    fn new(usage: &'static str) -> Self {
        Self {
            usage,
            clusters: 0,
            aligned: 0,
            bins: [Bin::default(); 101],
        }
    }
    fn rows<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        windows: &[i32; 101],
        width: i32,
        detail: &mut Report,
        summary: &mut Report,
    ) -> Result<(), Fault> {
        if self.aligned == 0 {
            return Ok(());
        }
        let total: f64 = windows.iter().map(|&x| f64::from(x)).sum();
        let starts: f64 = self.bins.iter().map(|x| f64::from(x.starts)).sum();
        let mean = starts / total;
        let rates: Vec<_> = self
            .bins
            .iter()
            .filter(|x| x.errors > 0)
            .map(|x| x.errors as f64 / x.bases as f64)
            .collect();
        let limit = caps(runtime::memory(ch)?.max)?;
        let mut scores = functions::phred_scores(ch, &limit, &rates)?.into_iter();
        let mut dropout = [0.; 2];
        let mut regions = [(0i32, 0.); 5];
        let empty = Value::str("");
        for (i, (&n, b)) in windows.iter().zip(&self.bins).enumerate() {
            let reads = f64::from(b.starts);
            let w = f64::from(n);
            let excess = (w / total - reads / starts) * 100.;
            if excess > 0. {
                dropout[usize::from(i > 50)] += excess;
            }
            let (norm, bar) = if n != 0 {
                let region = &mut regions[(i / 20).min(4)];
                region.0 = region.0.wrapping_add(n);
                region.1 += reads;
                ((reads / w) / mean, (reads.sqrt() / w) / mean)
            } else {
                (0., 0.)
            };
            let q = if b.errors > 0 {
                scores
                    .next()
                    .ok_or_else(|| Fault::Internal("missing phred score".into()))?
            } else {
                0
            };
            let mut row = vec![
                Value::str("All Reads"),
                Value::str(self.usage),
                Value::Int(i as i32),
                Value::Int(n),
                Value::Long(b.starts.into()),
                Value::Int(q),
                Value::double(norm),
                Value::double(bar),
            ];
            row.extend(vec![empty.clone(); 3]);
            detail.rows.push(row);
        }
        let mut row = vec![
            Value::str("All Reads"),
            Value::str(self.usage),
            Value::Int(width),
            Value::Long(self.clusters),
            Value::Long(self.aligned),
        ];
        row.extend(dropout.map(Value::double));
        row.extend(regions.map(|(w, r)| {
            Value::double(if w == 0 {
                0.
            } else {
                r / (f64::from(w) * mean)
            })
        }));
        row.extend(vec![empty; 3]);
        summary.rows.push(row);
        Ok(())
    }
}

pub(super) struct Gc {
    width: usize,
    windows: [i32; 101],
    bisulfite: bool,
    counts: Vec<Counts>,
    warnings: i32,
    index: i32,
    reference: Vec<u8>,
    bins: Vec<i8>,
}

impl Gc {
    pub fn new<T: Transport>(
        ch: &mut Channel<T>,
        path: &JavaString,
        width: usize,
        bisulfite: bool,
        unique: bool,
    ) -> Result<Self, Fault> {
        let mut sequence =
            ReferenceSequenceFileFactory::getReferenceSequenceFile(path.to_string_lossy())
                .map_err(|e| exception(ch, e.getClassName(), e.getMessage().map(str::to_owned)))?;
        let mut totals = [0i32; 101];
        while let Some(mut s) = sequence
            .nextSequence()
            .map_err(|e| exception(ch, e.getClassName(), e.getMessage().map(str::to_owned)))?
        {
            if width == 0 && s.getBases().len() > 1 {
                return Err(exception(
                    ch,
                    "java.lang.ArithmeticException",
                    Some("/ by zero".into()),
                ));
            }
            s.getBasesMut().make_ascii_uppercase();
            windows(s.getBases(), width, |_, gc| {
                if gc >= 0 {
                    let n = &mut totals[gc as usize];
                    *n = n.wrapping_add(1);
                }
            });
        }
        let mut counts = vec![Counts::new("ALL")];
        if unique {
            counts.push(Counts::new("UNIQUE"));
        }
        Ok(Self {
            width,
            windows: totals,
            bisulfite,
            counts,
            warnings: 0,
            index: -1,
            reference: vec![],
            bins: vec![],
        })
    }

    pub fn accept<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        r: &SAMRecord,
        reference: Option<&[u8]>,
    ) -> Result<(), Fault> {
        if self.warnings < 100 && r.getReadLength() == 0 {
            runtime::log(
                ch,
                CLASS,
                runtime::Level::Warning,
                None,
                &[
                    Value::str("Omitting read "),
                    Value::str(r.getReadName().unwrap_or("null")),
                    Value::str(" with '*' in SEQ field."),
                ],
            )?;
            self.warnings += 1;
            if self.warnings == 100 {
                runtime::log(
                    ch,
                    CLASS,
                    runtime::Level::Warning,
                    None,
                    &[Value::str(
                        "There are more than 100 reads with '*' in SEQ field in file.",
                    )],
                )?;
            }
            return Ok(());
        }
        let first = !r.getReadPairedFlag()
            || r.getFirstOfPairFlag()
                .map_err(|e| pair_error(ch, e.into()))?;
        let take = if r.getDuplicateReadFlag() { 1 } else { 2 };
        for c in self.counts.iter_mut().take(take) {
            c.clusters = c.clusters.wrapping_add(i64::from(first));
            c.aligned = c.aligned.wrapping_add(i64::from(!r.getReadUnmappedFlag()));
        }
        if r.getReadUnmappedFlag() {
            return Ok(());
        }
        let index = r
            .getReferenceIndex()
            .map_err(|e| pair_error(ch, e.into()))?;
        if self.index != index || self.bins.is_empty() {
            self.index = index;
            self.reference = reference
                .ok_or_else(|| Fault::Internal("missing reference".into()))?
                .to_ascii_uppercase();
            self.bins = vec![0; self.reference.len() + 1];
            windows(&self.reference, self.width, |i, gc| self.bins[i] = gc);
        }
        let pos = if r.getReadNegativeStrandFlag() {
            r.getAlignmentEnd()
                .map_err(|e| pair_error(ch, e.into()))?
                .wrapping_sub(self.width as i32)
        } else {
            r.getAlignmentStart()
        };
        if pos <= 0 {
            return Ok(());
        }
        let gc = *self
            .bins
            .get(pos as usize)
            .ok_or_else(|| bounds(ch, pos as usize, self.bins.len()))?;
        if gc < 0 {
            return Ok(());
        }
        let mismatches =
            SequenceUtil::countMismatchesWithBisulfite(r, &self.reference, self.bisulfite)
                .map_err(|e| exception(ch, e.className(), Some(e.getMessage())))?;
        let cigar = r.getCigar().map_err(|e| pair_error(ch, e.into()))?;
        let errors = mismatches
            .wrapping_add(SequenceUtil::countInsertedBases(cigar))
            .wrapping_add(SequenceUtil::countDeletedBases(cigar));
        for c in self.counts.iter_mut().take(take) {
            let b = &mut c.bins[gc as usize];
            b.starts = b.starts.wrapping_add(1);
            b.bases = b.bases.wrapping_add(i64::from(r.getReadLength()));
            b.errors = b.errors.wrapping_add(i64::from(errors));
        }
        Ok(())
    }
    pub fn reports<T: Transport>(&self, ch: &mut Channel<T>) -> Result<(Report, Report), Fault> {
        let mut detail = Report::default();
        let mut summary = Report::default();
        for c in &self.counts {
            c.rows(
                ch,
                &self.windows,
                self.width as i32,
                &mut detail,
                &mut summary,
            )?;
        }
        Ok((detail, summary))
    }
}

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
