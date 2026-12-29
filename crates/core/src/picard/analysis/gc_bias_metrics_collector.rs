//! Port of `picard/analysis/GcBiasMetricsCollector.java` (owner: T12).

#![allow(non_snake_case)]
use super::{
    gc_bias_detail_metrics::GcBiasDetailMetrics, gc_bias_summary_metrics::GcBiasSummaryMetrics,
    gc_bias_utils::GcBiasUtils, metric_accumulation_level::MetricAccumulationLevel,
};
use crate::helpers::metric_batches::Groups;
use crate::helpers::{
    exceptions::{self, Outcome, bounds, null, record_error},
    lifecycle,
};
use crate::picard::cmdline::command_line_program::NativeResult;
use crate::picard::metrics::{
    gc_bias_metrics::GcBiasMetrics,
    multi_level_collector::{ChildRef, CollectorFactory, MultiLevelCollector},
    multilevel_metrics::{MetricBean, MultilevelMetrics},
    per_unit_metric_collector::PerUnitMetricCollector,
    sam_record_and_reference::{RecordRef, ReferenceRef},
};
use ruhtsjdk::htsjdk::samtools::reference::ReferenceSequence;
use ruhtsjdk::htsjdk::samtools::{
    SAMReadGroupRecord,
    util::{QualityUtil, StringUtil},
};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, util::SequenceUtil};
use std::{cell::RefCell, collections::BTreeMap, rc::Rc, sync::Arc};

const BINS: usize = 101;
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
    gc: Option<Arc<Vec<i8>>>,
    shared: Option<Arc<ReferenceSequence>>,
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
    ) -> Outcome<Self> {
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
    ) -> Outcome<Self> {
        let state = GcState {
            scanWindowSize,
            bisulfite,
            windowsByGc,
            ignoreDuplicates,
            gc: None,
            shared: None,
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
    ) -> Outcome<f64> {
        let mut windowsTotal = 0i32;
        let mut sum = 0.0;
        for i in start..=end {
            let windows = *state
                .windowsByGc
                .get(i)
                .ok_or_else(|| bounds(i as i32, state.windowsByGc.len()))?;
            if windows != 0 {
                sum += f64::from(
                    *readsByGc
                        .get(i)
                        .ok_or_else(|| bounds(i as i32, readsByGc.len()))?,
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
        (width, bisulfite): (i32, bool),
        gcObj: &mut GcObject,
        rec: &SAMRecord,
        group: &'static str,
        gc: &[i8],
        refBases: &[u8],
    ) -> Outcome<()> {
        if !rec.getReadPairedFlag() || rec.getFirstOfPairFlag().map_err(record_error)? {
            gcObj.totalClusters += 1;
        }
        let pos = if rec.getReadNegativeStrandFlag() {
            rec.getAlignmentEnd()
                .map_err(record_error)?
                .wrapping_sub(width)
        } else {
            rec.getAlignmentStart()
        };
        gcObj.totalAlignedReads += 1;
        if pos > 0 {
            let bin = *gc.get(pos as usize).ok_or_else(|| bounds(pos, gc.len()))?;
            if bin >= 0 {
                let i = bin as usize;
                let count = gcObj
                    .readsByGc
                    .get_mut(i)
                    .ok_or_else(|| bounds(i32::from(bin), BINS))?;
                *count = count.wrapping_add(1);
                gcObj.basesByGc[i] += i64::from(rec.getReadLength());
                let n = SequenceUtil::countMismatchesWithBisulfite(rec, refBases, bisulfite)
                    .map_err(exceptions::library_error)?;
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

use super::single_pass_sam_program::{Plan, Totals};
pub(super) struct GcCounts {
    all: GcObject,
    unique: Option<GcObject>,
}

impl GcBiasMetricsCollector {
    // Equivalence: EQP-METRIC-BATCHES
    pub(super) fn plan(&self, reference: &Arc<ReferenceSequence>) -> Option<Plan> {
        let mut state = self.levels.factory.0.borrow_mut();
        if state.referenceIndex != reference.getContigIndex() {
            return None;
        }
        let gc = state.gc.clone()?;
        let options = (state.scanWindowSize, state.bisulfite);
        let unique = state.ignoreDuplicates;
        if state.shared.is_none() {
            let shared = {
                let upper = state.refBases.as_ref()?.borrow();
                if upper.getBases() == reference.getBases() {
                    reference.clone()
                } else {
                    Arc::new(ReferenceSequence::new(
                        upper.getName(),
                        upper.getContigIndex(),
                        upper.getBases(),
                    ))
                }
            };
            state.shared = Some(shared);
        }
        let bases = state.shared.clone()?;
        Some(Plan::new(
            || Ok(Groups::new()),
            move |counts, rec| {
                let row = counts.for_read(rec, || GcCounts {
                    all: GcObject::default(),
                    unique: unique.then(GcObject::default),
                })?;
                let add = |obj: &mut GcObject| -> Outcome<()> {
                    if rec.getReadUnmappedFlag() {
                        if !rec.getReadPairedFlag()
                            || rec.getFirstOfPairFlag().map_err(record_error)?
                        {
                            obj.totalClusters += 1;
                        }
                        Ok(())
                    } else {
                        Self::addRead(options, obj, rec, "", &gc, bases.getBases())
                    }
                };
                add(&mut row.all)?;
                if let Some(obj) = &mut row.unique
                    && !rec.getDuplicateReadFlag()
                {
                    add(obj)?;
                }
                Ok(())
            },
            Totals::Gc,
        ))
    }

    // Equivalence: EQP-METRIC-BATCHES
    pub(super) fn merge(&mut self, counts: Groups<GcCounts>) -> NativeResult<()> {
        for (group, row) in counts.rows {
            self.levels.accept_group(group.as_ref(), |unit| {
                let add = |data: &mut GcData, from: &GcObject| {
                    let to = data.get_mut(&unit.prefix).expect("prepared group");
                    to.totalClusters = to.totalClusters.wrapping_add(from.totalClusters);
                    to.totalAlignedReads =
                        to.totalAlignedReads.wrapping_add(from.totalAlignedReads);
                    if from.group.is_some() {
                        to.group = Some(unit.group);
                    }
                    for i in 0..BINS {
                        to.readsByGc[i] = to.readsByGc[i].wrapping_add(from.readsByGc[i]);
                        to.basesByGc[i] = to.basesByGc[i].wrapping_add(from.basesByGc[i]);
                        to.errorsByGc[i] = to.errorsByGc[i].wrapping_add(from.errorsByGc[i]);
                    }
                };
                add(&mut unit.gcData, &row.all);
                if let (Some(to), Some(from)) = (&mut unit.gcDataNonDups, &row.unique) {
                    add(to, from);
                }
                Ok(())
            })?;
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
    ) -> Outcome<Self::Arg> {
        Ok(GcBiasMetricsCollector::makeArg(record, reference))
    }
    fn makeChildCollector(
        &mut self,
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
    ) -> Outcome<Option<ChildRef<Self::Child>>> {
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
    fn updateTotalClusters(rec: &SAMRecord, gcData: &mut GcData) -> Outcome<()> {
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
    ) -> Outcome<()> {
        let gc = state
            .gc
            .as_ref()
            .ok_or_else(|| null("Missing GC window cache"))?;
        let reference = state
            .refBases
            .as_ref()
            .ok_or_else(|| null("Missing reference bases"))?
            .borrow();
        let obj = gcData
            .get_mut(prefix)
            .ok_or_else(|| null("Missing GC group"))?;
        GcBiasMetricsCollector::addRead(
            (state.scanWindowSize, state.bisulfite),
            obj,
            rec,
            group,
            gc,
            reference.getBases(),
        )
    }
    fn sum(values: &[i32]) -> f64 {
        values.iter().fold(0.0, |sum, &v| sum + f64::from(v))
    }
    fn addGcDataToFile(
        &self,
        mut file: Option<&mut Vec<GcBiasMetrics>>,
        gcData: &GcData,
        includeDuplicates: bool,
    ) -> Outcome<()> {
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
                d.READ_STARTS =
                    i64::from(*obj.readsByGc.get(i).ok_or_else(|| bounds(i as i32, BINS))?);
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
    pub(super) fn accept_read(
        &mut self,
        rec: &SAMRecord,
        reference: Option<&ReferenceRef>,
    ) -> Outcome<()> {
        // Java skips the first 100 empty reads. Later empty reads continue through the normal path.
        if self.logCounter < 100
            && rec
                .tryGetReadBases()
                .map_err(record_error)?
                .unwrap_or_default()
                .is_empty()
        {
            let log = lifecycle::log("GcBiasMetricsCollector");
            let name = rec.tryGetReadName().map_err(record_error)?;
            log.warn([format!(
                "Omitting read {} with '*' in SEQ field.",
                name.unwrap_or("null")
            )]);
            self.logCounter += 1;
            if self.logCounter == 100 {
                log.warn(["There are more than 100 reads with '*' in SEQ field in file."]);
            }
            return Ok(());
        }
        if !rec.getReadUnmappedFlag() {
            let mut state = self.state.borrow_mut();
            let index = rec.getReferenceIndex().map_err(record_error)?;
            if state.referenceIndex != index || state.gc.is_none() {
                let reference=reference.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.reference.ReferenceSequence.getBases()" because "ref" is null"#))?;
                {
                    let mut seq = reference.borrow_mut();
                    let bases = seq.getBasesMut();
                    StringUtil::toUpperCaseInPlace(bases);
                    let last = (bases.len() as i32).wrapping_sub(state.scanWindowSize);
                    state.shared = None;
                    state.gc = Some(Arc::new(GcBiasUtils::calculateAllGcs(
                        bases,
                        last,
                        state.scanWindowSize,
                    )?));
                }
                state.refBases = Some(reference.clone());
                state.referenceIndex = index;
            }
            Self::addReadToGcData(&state, rec, &mut self.gcData, &self.prefix, self.group)?;
            if let Some(unique) = self.gcDataNonDups.as_mut()
                && !rec.getDuplicateReadFlag()
            {
                Self::addReadToGcData(&state, rec, unique, &self.prefix, self.group)?;
            }
        } else {
            Self::updateTotalClusters(rec, &mut self.gcData)?;
            if let Some(unique) = self.gcDataNonDups.as_mut()
                && !rec.getDuplicateReadFlag()
            {
                Self::updateTotalClusters(rec, unique)?;
            }
        }
        Ok(())
    }
}
impl PerUnitMetricCollector<GcBiasCollectorArgs> for PerUnitGcBiasMetricsCollector {
    type File = Vec<GcBiasMetrics>;
    fn acceptRecord(&mut self, args: &GcBiasCollectorArgs) -> Outcome<()> {
        let record = args.rec.as_ref().ok_or_else(|| {
            null(
                r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadBases()" because "rec" is null"#,
            )
        })?;
        self.accept_read(&record.borrow(), args.reference.as_ref())
    }
    fn finish(&mut self) -> Outcome<()> {
        Ok(())
    }
    fn addMetricsToFile(&mut self, mut file: Option<&mut Self::File>) -> Outcome<()> {
        self.addGcDataToFile(file.as_deref_mut(), &self.gcData, true)?;
        if let Some(unique) = &self.gcDataNonDups {
            self.addGcDataToFile(file, unique, false)?;
        }
        Ok(())
    }
}

#[test]
fn gc_dropout_keeps_the_order_of_the_bins() {
    // Reversing the three positive contributions changes the last bit.
    let details: Vec<_> = [14335, 33095, 9147, 18490, 9178, 49552]
        .into_iter()
        .zip([13, 80, 33, 69, 91, 78])
        .enumerate()
        .map(|(i, (windows, reads))| GcBiasDetailMetrics {
            GC: i as i32,
            WINDOWS: windows,
            READ_STARTS: reads,
            ..Default::default()
        })
        .collect();
    let mut summary = GcBiasSummaryMetrics::new();
    GcBiasMetricsCollector::calculateDropoutMetrics(&details, &mut summary);
    assert_eq!(
        summary.AT_DROPOUT.to_bits(),
        25.506413397958056_f64.to_bits()
    );
}
