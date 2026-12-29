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

//! Port of picard/analysis/directed/TargetMetricsCollector.java (owner: T18).
#![allow(non_snake_case, clippy::too_many_arguments)]
use super::target_metrics::TargetMetrics;
use crate::helpers::{
    exceptions::{Outcome, bounds, error, library_error, picard_error, record_error},
    jvm_heap, lifecycle,
};
use crate::picard::{
    analysis::{
        metric_accumulation_level::MetricAccumulationLevel,
        theoretical_sensitivity::TheoreticalSensitivity,
    },
    filter::{
        counting_adapter_filter::CountingAdapterFilter, counting_filter::CountingFilter,
        counting_map_q_filter::CountingMapQFilter,
    },
    metrics::{
        multi_level_collector::{ChildRef, CollectorFactory, MultiLevelCollector},
        multilevel_metrics::MetricBean,
        per_unit_metric_collector::PerUnitMetricCollector,
        sam_record_and_reference::{RecordRef, ReferenceRef},
        sam_record_multi_level_collector::SAMRecordMultiLevelCollector,
    },
};
use ruhtsjdk::htsjdk::samtools::{
    AlignmentBlock, CigarOperator, SAMReadGroupRecord, SAMRecord, SAMUtils,
    metrics::{MetricBase, MetricsFile},
    reference::ReferenceSequenceFile,
    util::{
        FormatUtil, Histogram, IOUtil, Interval, IntervalList, Locatable, OverlapDetector,
        QualityUtil, SequenceUtil, StringUtil,
    },
};
use rupicard_jdk::java::lang::throwable::JavaException;
use std::{
    cell::{Cell, Ref, RefCell},
    fs::File,
    io::{BufWriter, Write},
    path::PathBuf,
    rc::Rc,
};
pub const NEAR_PROBE_DISTANCE_DEFAULT: i32 = 250;
pub type Convert = fn(&TargetMetrics) -> Outcome<MetricBase>;
fn io_failure(e: impl std::fmt::Display) -> JavaException {
    error("htsjdk.samtools.util.RuntimeIOException", e.to_string())
}
fn quality(bases: &[u8], i: i32) -> Result<i32, JavaException> {
    bases
        .get(i as usize)
        .map(|&q| i32::from(q as i8))
        .ok_or_else(|| bounds(i, bases.len()))
}
#[derive(Debug, Clone)]
pub struct Coverage {
    pub interval: Interval,
    depths: Vec<i32>,
    pub readCount: i64,
}
impl Coverage {
    pub fn new(i: &Interval, padding: i32) -> Outcome<Self> {
        let len = i.length().wrapping_add(padding.wrapping_mul(2));
        let size = jvm_heap::array_length(len, size_of::<i32>())?;
        Ok(Self {
            interval: i.clone(),
            depths: vec![0; size],
            readCount: 0,
        })
    }
    pub fn addBase(&mut self, offset: i32) {
        self.addBaseBy(offset, 1)
    }
    pub fn addBaseBy(&mut self, offset: i32, depth: i32) {
        if let Some(v) = self.depths.get_mut(offset as usize)
            && *v < i32::MAX.wrapping_sub(depth)
        {
            *v = v.wrapping_add(depth);
        }
    }
    pub fn incrementReadCount(&mut self) {
        self.readCount = self.readCount.wrapping_add(1)
    }
    pub fn hasCoverage(&self) -> bool {
        self.depths.iter().any(|v| *v > 0)
    }
    /// Java returns the array itself, so a caller could change it. Picard's callers only read it.
    pub fn getDepths(&self) -> &[i32] {
        &self.depths
    }
    pub fn getTotal(&self) -> i64 {
        self.depths.iter().fold(0i64, |total, &depth| {
            if total < i64::MAX.wrapping_sub(depth as i64) {
                total.wrapping_add(depth as i64)
            } else {
                i64::MAX
            }
        })
    }
    pub fn toString(&self) -> String {
        format!(
            "TargetedMetricCollector(interval={}, depths = [{}])",
            self.interval.toString(),
            StringUtil::intValuesToString(&self.depths)
        )
    }
}
fn detector(input: &[Interval], distance: i32) -> Outcome<OverlapDetector<usize>> {
    let mut index = OverlapDetector::new(distance.wrapping_neg(), 0);
    index
        .addAll(&(0..input.len()).collect::<Vec<_>>(), input)
        .map_err(picard_error)?;
    Ok(index)
}
// All Java accumulation levels share these four histograms. Preserve their
// mutations even when a later unit fails its consistency check.
struct Histograms {
    high: Histogram<i32>,
    depth: Histogram<i32>,
    quality: Histogram<i32>,
    uncapped: Histogram<i32>,
}
impl Histograms {
    fn new() -> Self {
        Self {
            high: Histogram::withLabels("coverage_or_base_quality", "high_quality_coverage_count"),
            depth: Histogram::withLabels("coverage_or_base_quality", "unfiltered_coverage_count"),
            quality: Histogram::withLabels("baseq", "unfiltered_baseq_count"),
            uncapped: Histogram::withLabels("baseq", "unfiltered_baseq_count"),
        }
    }
}
pub struct TargetFactory {
    shared: Rc<PanelContext>,
}
pub struct PanelContext {
    targets: Vec<Interval>,
    probes: Vec<Interval>,
    target_index: OverlapDetector<usize>,
    probe_index: OverlapDetector<usize>,
    target_count: usize,
    genome: i64,
    probe_territory: i64,
    target_territory: i64,
    gc: Option<Vec<f64>>,
    name: Option<String>,
    per_target: Option<PathBuf>,
    per_base: Option<PathBuf>,
    mapq: i32,
    baseq: i32,
    clip: bool,
    indels: bool,
    near: Cell<i32>,
    no_side_effects: Cell<bool>,
    cap: i32,
    sample_size: i32,
    hist: RefCell<Histograms>,
    convert: Convert,
}
pub struct TargetMetricsCollector {
    pub levels: MultiLevelCollector<TargetFactory>,
}
impl TargetMetricsCollector {
    pub fn getNearProbeDistance(&self) -> i32 {
        self.levels.factory.shared.near.get()
    }
    // As in Java the setter does not rebuild the existing overlap detector.
    pub fn setNearProbeDistance(&self, distance: i32) {
        self.levels.factory.shared.near.set(distance)
    }
    pub fn setNoSideEffects(&self, value: bool) {
        self.levels.factory.shared.no_side_effects.set(value)
    }
    pub fn convertMetric(&self, target: &TargetMetrics) -> Outcome<MetricBase> {
        (self.levels.factory.shared.convert)(target)
    }
    pub fn getNumBasesPassingMinimumBaseQuality(
        record: &SAMRecord,
        block: &AlignmentBlock,
        min: i32,
    ) -> Outcome<i32> {
        let start = block.getReadStart();
        let end = start.wrapping_add(block.getLength()).wrapping_sub(1);
        let qualities = record
            .tryGetBaseQualities()
            .map_err(record_error)?
            .unwrap_or_default();
        let mut n = 0;
        for i in start..=end {
            if quality(qualities, i.wrapping_sub(1))? >= min {
                n += 1
            }
        }
        Ok(n)
    }
    pub fn reflectiveCopy<M: MetricBean>(
        target: &TargetMetrics,
        out: &mut M,
        target_keys: Option<&[&str]>,
        output_keys: Option<&[&str]>,
    ) -> Outcome<()> {
        let (keys, outputs) = match (target_keys, output_keys) {
            (None, Some(v)) => {
                return Err(picard_error(format!(
                    "Target keys is null but output keys == {}",
                    v.join(",")
                ))
                .into());
            }
            (Some(v), None) => {
                return Err(picard_error(format!(
                    "Output keys is null but target keys == {}",
                    v.join(",")
                ))
                .into());
            }
            (Some(a), Some(b)) if a.len() != b.len() => {
                return Err(picard_error(format!(
                    "Target keys and output keys do not have the same length: targetKeys == ({}) outputKeys == ({})",
                    a.join(","),
                    b.join(",")
                )).into());
            }
            (Some(a), Some(b)) => (a, b),
            _ => (&[] as &[&str], &[] as &[&str]),
        };
        let row = target.to_metric_base();
        for field in row.fields() {
            if M::FIELD_NAMES.contains(&field.name.as_str()) {
                out.set_field(&field.name, &field.value).map_err(|_| {
                    picard_error(format!(
                        "Exception while copying targetMetrics to {}",
                        M::CLASS
                    ))
                })?;
            }
        }
        for (&src, &dst) in keys.iter().zip(outputs) {
            let failure = || {
                picard_error(format!(
                    "Exception while copying TargetMetrics.{src} to {}.{dst}",
                    M::CLASS
                ))
            };
            let f = row
                .fields()
                .iter()
                .find(|f| f.name == src)
                .ok_or_else(failure)?;
            out.set_field(dst, &f.value).map_err(|_| failure())?;
        }
        Ok(())
    }
    pub fn new(
        accumulation: &[MetricAccumulationLevel],
        groups: &[SAMReadGroupRecord],
        reference: Option<&mut dyn ReferenceSequenceFile>,
        per_target: Option<PathBuf>,
        per_base: Option<PathBuf>,
        targets: &IntervalList,
        probes: &IntervalList,
        name: Option<String>,
        near: i32,
        mapq: i32,
        baseq: i32,
        clip: bool,
        cap: i32,
        sample_size: i32,
        convert: Convert,
    ) -> Outcome<Self> {
        Self::newWithOptions(
            accumulation,
            groups,
            reference,
            per_target,
            per_base,
            targets,
            probes,
            name,
            near,
            mapq,
            baseq,
            clip,
            false,
            false,
            cap,
            sample_size,
            convert,
        )
    }
    pub fn newWithOptions(
        accumulation: &[MetricAccumulationLevel],
        groups: &[SAMReadGroupRecord],
        reference: Option<&mut dyn ReferenceSequenceFile>,
        per_target: Option<PathBuf>,
        per_base: Option<PathBuf>,
        targets: &IntervalList,
        probes: &IntervalList,
        name: Option<String>,
        near: i32,
        mapq: i32,
        baseq: i32,
        clip: bool,
        no_side_effects: bool,
        indels: bool,
        cap: i32,
        sample_size: i32,
        convert: Convert,
    ) -> Outcome<Self> {
        let probe_vec = probes
            .uniqued()
            .map_err(picard_error)?
            .getIntervals()
            .to_vec();
        let probe_index = detector(&probe_vec, near)?;
        let target_vec = targets
            .uniqued()
            .map_err(picard_error)?
            .getIntervals()
            .to_vec();
        let target_index = detector(&target_vec, 0)?;
        let mut gc = None;
        if let Some(fasta) = reference {
            let mut values = Vec::with_capacity(target_vec.len());
            for target in &target_vec {
                let seq = fasta
                    .getSubsequenceAt(
                        target.getContig().unwrap_or_default(),
                        target.getStart().into(),
                        target.getEnd().into(),
                    )
                    .map_err(library_error)?
                    .ok_or_else(|| {
                        error(
                            "java.lang.NullPointerException",
                            "Reference subsequence unavailable",
                        )
                    })?;
                values.push(SequenceUtil::calculateGc(seq.getBases()));
            }
            gc = Some(values);
        }
        let setup = PanelContext {
            target_territory: Interval::countBases(&target_vec),
            probe_territory: Interval::countBases(&probe_vec),
            targets: target_vec,
            probes: probe_vec,
            target_index,
            probe_index,
            target_count: targets.getIntervals().len(),
            genome: probes
                .getHeader()
                .getSequenceDictionary()
                .getReferenceLength(),
            gc,
            name,
            per_target,
            per_base,
            mapq,
            baseq,
            clip,
            indels,
            near: Cell::new(near),
            no_side_effects: Cell::new(no_side_effects),
            cap,
            sample_size,
            hist: RefCell::new(Histograms::new()),
            convert,
        };
        let mut levels = MultiLevelCollector::new(TargetFactory {
            shared: Rc::new(setup),
        });
        let groups = groups.iter().cloned().map(Some).collect::<Vec<_>>();
        levels.setup(Some(accumulation), Some(&groups))?;
        Ok(Self { levels })
    }

    pub fn makeChildCollector(
        ctx: &Rc<PanelContext>,
        sample: Option<&str>,
        library: Option<&str>,
        group: Option<&str>,
    ) -> Outcome<PerUnitTargetMetricCollector> {
        let mut child = PerUnitTargetMetricCollector::new(ctx.clone(), sample, library, group)?;
        if let Some(name) = &ctx.name {
            child.setBaitSetName(Some(name.to_owned()))
        }
        Ok(child)
    }
    pub fn makeAllReadCollector(ctx: &Rc<PanelContext>) -> Outcome<PerUnitTargetMetricCollector> {
        let mut child = Self::makeChildCollector(ctx, None, None, None)?;
        child.setPerTargetOutput(ctx.per_target.clone());
        child.setPerBaseOutput(ctx.per_base.clone());
        Ok(child)
    }
    pub fn getBaseQualityHistogram(&self) -> Ref<'_, Histogram<i32>> {
        Ref::map(self.levels.factory.shared.hist.borrow(), |h| &h.quality)
    }
    pub fn getDepthHistogram(&self) -> Ref<'_, Histogram<i32>> {
        Ref::map(self.levels.factory.shared.hist.borrow(), |h| &h.depth)
    }
    pub fn acceptRecord(&mut self, rec: RecordRef) -> Outcome<()> {
        self.levels.acceptRecord(Some(rec), None)
    }
    pub fn finish(&mut self) -> Outcome<()> {
        self.levels.finish()
    }
    pub fn addAllLevelsToFile(&mut self, out: &mut MetricsFile<i32>) -> Outcome<()> {
        self.levels.addAllLevelsToFile(Some(out))
    }
}
impl CollectorFactory for TargetFactory {
    type Arg = Option<RecordRef>;
    type Child = PerUnitTargetMetricCollector;
    fn makeArg(
        &mut self,
        r: Option<RecordRef>,
        reference: Option<ReferenceRef>,
    ) -> Outcome<Self::Arg> {
        Ok(SAMRecordMultiLevelCollector::makeArg(r, reference))
    }
    fn makeChildCollector(
        &mut self,
        s: Option<&str>,
        l: Option<&str>,
        r: Option<&str>,
    ) -> Outcome<Option<ChildRef<Self::Child>>> {
        Ok(Some(Rc::new(RefCell::new(
            TargetMetricsCollector::makeChildCollector(&self.shared, s, l, r)?,
        ))))
    }
    fn makeAllReadCollector(&mut self) -> Outcome<Option<ChildRef<Self::Child>>> {
        Ok(Some(Rc::new(RefCell::new(
            TargetMetricsCollector::makeAllReadCollector(&self.shared)?,
        ))))
    }
}
/// Where the last search in the targets of a read ended. Within a read the position decreases only
/// if a CIGAR covers so much of the reference that it wraps.
struct Cursor {
    pos: i32,
    next: usize,
}
/// The range of a read, for a query without a new `Interval`.
struct ReadSpan<'a> {
    contig: &'a str,
    start: i32,
    end: i32,
}
impl Locatable for ReadSpan<'_> {
    fn getContig(&self) -> Option<&str> {
        Some(self.contig)
    }
    fn getStart(&self) -> i32 {
        self.start
    }
    fn getEnd(&self) -> i32 {
        self.end
    }
}
pub struct PerUnitTargetMetricCollector {
    ctx: Rc<PanelContext>,
    pub metrics: TargetMetrics,
    per_target: Option<PathBuf>,
    per_base: Option<PathBuf>,
    high: Vec<Coverage>,
    unfiltered: Vec<Coverage>,
    max_depth: i64,
    baseq: [i64; 127],
    uncapped: [i64; 127],
    adapter: CountingAdapterFilter,
    mapq: CountingMapQFilter,
}
impl PerUnitTargetMetricCollector {
    pub fn new(
        ctx: Rc<PanelContext>,
        sample: Option<&str>,
        library: Option<&str>,
        read_group: Option<&str>,
    ) -> Outcome<Self> {
        let mut metrics = TargetMetrics {
            PROBE_SET: ctx.name.clone(),
            PROBE_TERRITORY: ctx.probe_territory,
            ..TargetMetrics::default()
        };
        metrics.TARGET_TERRITORY = ctx.target_territory;
        metrics.GENOME_SIZE = ctx.genome;
        metrics.SAMPLE = sample.map(str::to_owned);
        metrics.LIBRARY = library.map(str::to_owned);
        metrics.READ_GROUP = read_group.map(str::to_owned);
        let high = ctx
            .targets
            .iter()
            .map(|i| Coverage::new(i, 0))
            .collect::<Outcome<Vec<_>>>()?;
        Ok(Self {
            high: high.clone(),
            unfiltered: high,
            metrics,
            per_target: None,
            per_base: None,
            max_depth: 0,
            baseq: [0; 127],
            uncapped: [0; 127],
            adapter: CountingAdapterFilter::new()?,
            mapq: CountingMapQFilter::new(ctx.mapq),
            ctx,
        })
    }
    pub fn setPerTargetOutput(&mut self, p: Option<PathBuf>) {
        self.per_target = p;
    }
    pub fn setPerBaseOutput(&mut self, p: Option<PathBuf>) {
        self.per_base = p;
    }
    pub fn setBaitSetName(&mut self, s: Option<String>) {
        self.metrics.PROBE_SET = s;
    }
    pub fn getCoverageByTarget(&self) -> &[Coverage] {
        &self.high
    }
    // Equivalence: EQP-TARGET-COVERAGE
    /// The target that contains `pos`, if any, and the number of positions from `pos` on for which
    /// this answer stays the same.
    ///
    /// Java returns whether any of the overlapping targets contains the position and then loops
    /// over all of them again. It compares positions only. `targets` come from one query for the
    /// read, so all lie on its contig. They are in the order of their coordinates and, because they
    /// are `uniqued`, disjoint. So at most one contains the position. The search starts at the first
    /// one that does not end before the last position, unless the position has decreased.
    fn overlapsAny(
        panel: &[Interval],
        pos: i32,
        targets: &[usize],
        last: &mut Cursor,
    ) -> (Option<usize>, i32) {
        if pos < last.pos {
            last.next = 0;
        }
        last.pos = pos;
        while let Some(&index) = targets.get(last.next) {
            let target = &panel[index];
            if Self::overlapsInterval(pos, target) {
                return (
                    Some(index),
                    target.getEnd().saturating_sub(pos).saturating_add(1),
                );
            }
            if pos < target.getStart() {
                return (None, target.getStart().saturating_sub(pos));
            }
            last.next += 1;
        }
        (None, i32::MAX)
    }
    fn overlapsInterval(pos: i32, i: &Interval) -> bool {
        pos >= i.getStart() && pos <= i.getEnd()
    }
    // Equivalence: EQP-TARGET-COVERAGE
    /// The body of Java's loop over the bases of a read, for bases with these qualities at
    /// consecutive positions from `pos` on, which all lie in `target` or all in none.
    ///
    /// Java adds one for each base. PCT_EXC_BASEQ and PCT_EXC_OFF_TARGET are floating-point
    /// numbers, but until `finish` they are only counters too. Up to 2^53, adding the number of
    /// bases at once gives the same value.
    ///
    /// A quality of 127 in a target is an error, which ends the command without output. The
    /// counters for the bases behind it have been increased by then, unlike in Java.
    fn accept_bases(
        &mut self,
        qualities: &[u8],
        pos: i32,
        target: Option<usize>,
        covered: Option<&mut Vec<usize>>,
        paired: bool,
    ) -> Outcome<()> {
        let min = self.ctx.baseq;
        let high = |quality: i32| quality >= min;
        let passed = qualities.iter().filter(|&&q| high(i32::from(q as i8)));
        let passed = passed.count();
        let m = &mut self.metrics;
        m.PCT_EXC_BASEQ += (qualities.len() - passed) as f64;
        let Some(index) = target else {
            m.PCT_EXC_OFF_TARGET += passed as f64;
            return Ok(());
        };
        m.ON_TARGET_BASES += passed as i64;
        m.ON_TARGET_FROM_PAIR_BASES += if paired { passed as i64 } else { 0 };
        // Inserted bases have no position in the target.
        let Some(covered) = covered else {
            return Ok(());
        };
        let offset = pos - self.ctx.targets[index].getStart();
        let (unfiltered, filtered) = (&mut self.unfiltered[index], &mut self.high[index]);
        for (&q, j) in qualities.iter().zip(offset..) {
            let q = i32::from(q as i8);
            if q <= 2 {
                continue;
            }
            unfiltered.addBase(j);
            if q >= 127 {
                return Err(bounds(q, 127).into());
            }
            if unfiltered.depths[j as usize] <= self.ctx.cap {
                self.baseq[q as usize] += 1
            }
            self.uncapped[q as usize] += 1;
            if high(q) {
                filtered.addBase(j);
                self.max_depth = self.max_depth.max(i64::from(filtered.depths[j as usize]));
                if covered.last() != Some(&index) && !covered.contains(&index) {
                    filtered.incrementReadCount();
                    covered.push(index);
                }
            }
        }
        Ok(())
    }
    fn calculateTargetCoverageMetrics(&mut self) -> Outcome<()> {
        let m = &mut self.metrics;
        let h = &mut self.ctx.hist.borrow_mut().high;
        for i in 0..self.max_depth as i32 {
            h.incrementBy(i, 0.0)
        }
        let mut zeros = 0i32;
        let mut total = 0i64;
        let mut min_depth = i64::MAX;
        const COUNTS: [i32; 18] = [
            0, 1, 2, 10, 20, 30, 40, 50, 100, 250, 500, 1000, 2500, 5000, 10000, 25000, 50000,
            100000,
        ];
        let mut bases = [0i32; 18];
        for c in &self.high {
            if !c.hasCoverage() {
                zeros += 1;
                h.incrementBy(0, c.interval.length() as f64);
                bases[0] = bases[0].wrapping_add(c.interval.length());
                min_depth = 0;
                continue;
            }
            for &d in c.getDepths() {
                total = total.wrapping_add(d as i64);
                h.increment(d);
                min_depth = min_depth.min(d as i64);
                for (n, threshold) in bases.iter_mut().zip(COUNTS) {
                    if d < threshold {
                        break;
                    }
                    *n = n.wrapping_add(1);
                }
            }
        }
        if bases[0]
            != self
                .high
                .iter()
                .fold(0i32, |a, v| a.wrapping_add(v.interval.length()))
        {
            return Err(picard_error(
                "the number of target bases with at least 0x coverage does not equal the number of target bases",
            ).into());
        }
        m.MEAN_TARGET_COVERAGE = total as f64 / m.TARGET_TERRITORY as f64;
        m.MEDIAN_TARGET_COVERAGE = h.getMedian().map_err(picard_error)?;
        m.MAX_TARGET_COVERAGE = self.max_depth;
        m.MIN_TARGET_COVERAGE = min_depth.min(self.max_depth);
        m.FOLD_80_BASE_PENALTY = m.MEAN_TARGET_COVERAGE
            / h.getPercentile(0.2)
                .map_err(|e| error("java.lang.IllegalStateException", e))?;
        m.ZERO_CVG_TARGETS_PCT = zeros as f64 / self.ctx.target_count as f64;
        m.PCT_TARGET_BASES_1X = bases[1] as f64 / bases[0] as f64;
        m.PCT_TARGET_BASES_2X = bases[2] as f64 / bases[0] as f64;
        m.PCT_TARGET_BASES_10X = bases[3] as f64 / bases[0] as f64;
        m.PCT_TARGET_BASES_20X = bases[4] as f64 / bases[0] as f64;
        m.PCT_TARGET_BASES_30X = bases[5] as f64 / bases[0] as f64;
        m.PCT_TARGET_BASES_40X = bases[6] as f64 / bases[0] as f64;
        m.PCT_TARGET_BASES_50X = bases[7] as f64 / bases[0] as f64;
        m.PCT_TARGET_BASES_100X = bases[8] as f64 / bases[0] as f64;
        m.PCT_TARGET_BASES_250X = bases[9] as f64 / bases[0] as f64;
        m.PCT_TARGET_BASES_500X = bases[10] as f64 / bases[0] as f64;
        m.PCT_TARGET_BASES_1000X = bases[11] as f64 / bases[0] as f64;
        m.PCT_TARGET_BASES_2500X = bases[12] as f64 / bases[0] as f64;
        m.PCT_TARGET_BASES_5000X = bases[13] as f64 / bases[0] as f64;
        m.PCT_TARGET_BASES_10000X = bases[14] as f64 / bases[0] as f64;
        m.PCT_TARGET_BASES_25000X = bases[15] as f64 / bases[0] as f64;
        m.PCT_TARGET_BASES_50000X = bases[16] as f64 / bases[0] as f64;
        m.PCT_TARGET_BASES_100000X = bases[17] as f64 / bases[0] as f64;
        Ok(())
    }
    fn calculateTheoreticalHetSensitivity(&mut self) -> Outcome<()> {
        // Java's histogram has an object for each depth, one for its key and one for the entry.
        jvm_heap::reserve(self.ctx.cap, 72)?;
        let mut h = self.ctx.hist.borrow_mut();
        for i in 0..self.ctx.cap {
            h.depth.incrementBy(i, 0.0);
        }
        for c in &self.unfiltered {
            if !c.hasCoverage() {
                h.depth.incrementBy(0, c.interval.length() as f64);
                continue;
            }
            for &d in c.getDepths() {
                h.depth.increment(d.min(self.ctx.cap))
            }
        }
        if self.baseq.iter().copied().fold(0i64, i64::wrapping_add) as f64
            != h.depth.getSum().map_err(picard_error)?
        {
            return Err(picard_error(
                "numbers of bases in the base quality histogram and the coverage histogram are not equal",
            ).into());
        }
        for (i, &amount) in self.baseq.iter().enumerate() {
            h.quality.incrementBy(i as i32, amount as f64)
        }
        for (i, &amount) in self.uncapped.iter().enumerate() {
            h.uncapped.incrementBy(i as i32, amount as f64)
        }
        let depth = TheoreticalSensitivity::normalizeHistogram(Some(&h.depth))?;
        let q = TheoreticalSensitivity::normalizeHistogram(Some(&h.quality))?;
        let s = TheoreticalSensitivity::hetSNPSensitivity(&depth, &q, self.ctx.sample_size, 3.0)?;
        self.metrics.HET_SNP_SENSITIVITY = s;
        self.metrics.HET_SNP_Q = QualityUtil::getPhredScoreFromErrorProbability(1.0 - s) as f64;
        Ok(())
    }
    fn emitPerBaseCoverageIfRequested(&self) -> Outcome<()> {
        let Some(path) = &self.per_base else {
            return Ok(());
        };
        let mut out = IOUtil::openFileForBufferedWriting(path).map_err(io_failure)?;
        // PrintWriter suppresses write exceptions once opened.
        let _ = writeln!(out, "chrom\tpos\ttarget\tcoverage");
        for c in &self.high {
            let i = &c.interval;
            for (j, v) in c.getDepths().iter().enumerate() {
                let _ = writeln!(
                    out,
                    "{}\t{}\t{}\t{v}",
                    i.getContig().unwrap_or("null"),
                    i.getStart().wrapping_add(j as i32),
                    i.getName().unwrap_or("null")
                );
            }
        }
        let _ = out.flush();
        Ok(())
    }
    fn calculateGcMetrics(&mut self) -> Outcome<()> {
        let Some(gc) = self.ctx.gc.as_ref() else {
            return Ok(());
        };
        let log = lifecycle::log("TargetMetricsCollector");
        log.info(["Calculating GC metrics"]);
        let mut out = if let Some(path) = &self.per_target {
            let mut w = BufWriter::new(File::create(path).map_err(io_failure)?);
            let _ = writeln!(
                w,
                "chrom\tstart\tend\tlength\tname\t%gc\tmean_coverage\tnormalized_coverage\tmin_normalized_coverage\tmax_normalized_coverage\tmin_coverage\tmax_coverage\tpct_0x\tread_count"
            );
            Some(w)
        } else {
            None
        };
        let fmt = FormatUtil::new();
        let mut target = [0i64; 101];
        let mut aligned = [0i64; 101];
        for (c, &fraction) in self.high.iter().zip(gc) {
            let i = &c.interval;
            if i.length() <= 0 {
                log.warn([format!("interval of length zero found: {i} skipped.")]);
                continue;
            }
            let bin = (fraction * 100.).round() as usize;
            target[bin] += i64::from(i.length());
            aligned[bin] += c.getTotal();
            if let Some(w) = out.as_mut() {
                let mean = self.metrics.MEAN_TARGET_COVERAGE;
                let coverage = c.getTotal() as f64 / i.length() as f64;
                let min = c.getDepths().iter().min().copied().unwrap_or_default() as f64;
                let max = c.getDepths().iter().max().copied().unwrap_or_default() as f64;
                let pct =
                    c.getDepths().iter().filter(|&&d| d == 0).count() as f64 / i.length() as f64;
                let _ = write!(
                    w,
                    "{}\t{}\t{}\t{}\t{}",
                    i.getContig().unwrap_or("null"),
                    i.getStart(),
                    i.getEnd(),
                    i.length(),
                    i.getName().unwrap_or("null")
                );
                for v in [
                    fraction,
                    coverage,
                    coverage / mean,
                    min / mean,
                    max / mean,
                    min,
                    max,
                    pct,
                ] {
                    let _ = write!(w, "\t{}", fmt.formatDouble(v));
                }
                let _ = writeln!(w, "\t{}", fmt.formatLong(c.readCount));
            }
        }
        drop(out);
        let total_target = target.iter().sum::<i64>() as f64;
        let total_bases = aligned.iter().sum::<i64>() as f64;
        for i in 0..=100 {
            let dropout =
                (aligned[i] as f64 / total_bases - target[i] as f64 / total_target) * 100.;
            if dropout < 0.0 {
                if i <= 50 {
                    self.metrics.AT_DROPOUT += dropout.abs()
                }
                if i >= 50 {
                    self.metrics.GC_DROPOUT += dropout.abs()
                }
            }
        }
        Ok(())
    }
}
use crate::helpers::metric_batches::{Reads, Routed, Scan, Spans};
use crate::picard::{
    cmdline::command_line_program::NativeResult, filter::counting_filter::FilterCounts,
};
use std::sync::Arc;

struct ReadPanel<'a> {
    targets: &'a [Interval],
    probes: &'a [Interval],
    clip: bool,
    no_side_effects: bool,
    indels: bool,
}

/// The same filter, clipping and CIGAR walk for direct accumulation
/// and for a job that defers coverage to the owner of the depth arrays.
trait TargetRead {
    fn metrics(&mut self) -> &mut TargetMetrics;
    fn filters(&mut self) -> (&mut CountingAdapterFilter, &mut CountingMapQFilter);
    fn bases(
        &mut self,
        qualities: &[u8],
        pos: i32,
        target: Option<usize>,
        covered: Option<&mut Vec<usize>>,
        paired: bool,
    ) -> Outcome<()>;

    // Equivalence: EQP-TARGET-COVERAGE
    fn process(
        &mut self,
        r: &mut SAMRecord,
        panel: ReadPanel<'_>,
        overlaps: impl FnOnce(&ReadSpan<'_>) -> (Vec<usize>, Vec<usize>),
    ) -> Outcome<()> {
        if r.isSecondaryAlignment() {
            return Ok(());
        }
        let primary = !r.getSupplementaryAlignmentFlag();
        let mapped = !r.getReadUnmappedFlag();
        let paired = r.getReadPairedFlag()
            && mapped
            && !r.getMateUnmappedFlag().map_err(record_error)?
            && primary;
        let blocks = if mapped {
            r.getAlignmentBlocks().map_err(record_error)?
        } else {
            &[]
        };
        let aligned = blocks
            .iter()
            .fold(0i32, |n, b| n.wrapping_add(b.getLength())) as i64;
        let unique = !r.getDuplicateReadFlag();
        let m = self.metrics();
        if primary {
            m.TOTAL_READS += 1
        }
        if r.getReadFailsVendorQualityCheckFlag() {
            return Ok(());
        }
        if primary {
            m.PF_READS += 1;
            m.PF_BASES += i64::from(r.getReadLength());
            m.PF_UNIQUE_READS += i64::from(unique);
            m.PF_UQ_READS_ALIGNED += i64::from(unique && mapped);
        }
        if !mapped {
            return Ok(());
        }
        m.PF_BASES_ALIGNED += aligned;
        if unique {
            m.PF_UQ_BASES_ALIGNED += aligned;
        }
        let read = ReadSpan {
            contig: r.getReferenceName(),
            start: r.getAlignmentStart(),
            end: r.getAlignmentEnd().map_err(record_error)?,
        };
        let (targets, probes) = overlaps(&read);
        if probes.is_empty() {
            m.OFF_PROBE_BASES += aligned;
        } else {
            if paired && r.getFirstOfPairFlag().map_err(record_error)? {
                m.PF_SELECTED_PAIRS += 1;
                m.PF_SELECTED_UNIQUE_PAIRS += i64::from(unique);
            }
            // Java tests each aligned base against each bait. The bases of a block which lie in a
            // bait are the intersection of two ranges, and this adds its length. The results are equal
            // unless a block ends at position 2^31-1, where Java's loop does not end. If the last
            // position wraps around, both add nothing. Java counts in an `int`: the baits
            // are `uniqued`, so a base counts at most once, and the two counts are equal as long as
            // the CIGAR aligns fewer than 2^31 bases.
            let mut on = 0i64;
            for n in probes {
                let bait = &panel.probes[n];
                for b in blocks {
                    let start = b.getReferenceStart().max(bait.getStart());
                    let end = b
                        .getReferenceStart()
                        .wrapping_add(b.getLength() - 1)
                        .min(bait.getEnd());
                    on += (i64::from(end) - i64::from(start) + 1).max(0);
                }
            }
            m.ON_PROBE_BASES += on;
            m.NEAR_PROBE_BASES += aligned - on;
        }
        if !unique {
            m.PCT_EXC_DUPE += aligned as f64;
            return Ok(());
        }
        // Every error that comes here is a JavaException. The only other one could come from the
        // alignment blocks, which a filter counts, but they have been decoded above.
        let filter_error = |e: Box<dyn std::error::Error>| {
            e.downcast::<JavaException>()
                .map(|e| *e)
                .unwrap_or_else(|e| picard_error(e.to_string()))
        };
        let (adapter, mapq) = self.filters();
        if adapter.filterOut(r).map_err(filter_error)? || mapq.filterOut(r).map_err(filter_error)? {
            return Ok(());
        }
        let clipped;
        let saved;
        let rec: &SAMRecord;
        let bases: &[u8];
        if panel.clip {
            let n = SAMUtils::getNumOverlappingAlignedBasesToClip(r).map_err(library_error)?;
            // Java captures the original array before clipping, including when clipping mutates the argument.
            let original = r.tryGetBaseQualities().map_err(record_error)?;
            saved = (n > 0).then(|| original.unwrap_or_default().to_vec());
            clipped = SAMUtils::clipOverlappingAlignedBasesBy(r, n, panel.no_side_effects)
                .map_err(library_error)?;
            self.metrics().PCT_EXC_OVERLAP += n as f64;
            if clipped.getReadUnmappedFlag() {
                return Ok(());
            }
            rec = clipped.as_ref();
            bases = match &saved {
                Some(saved) => saved,
                None => rec
                    .tryGetBaseQualities()
                    .map_err(record_error)?
                    .unwrap_or_default(),
            };
        } else {
            rec = r;
            bases = r
                .tryGetBaseQualities()
                .map_err(record_error)?
                .unwrap_or_default();
        }
        // The set `coveredTargets`, with the present target at the end.
        let mut covered = Vec::new();
        let mut last = Cursor {
            pos: i32::MIN,
            next: 0,
        };
        let indels = panel.indels;
        let mut offset = 0i32;
        let mut pos = rec.getAlignmentStart();
        for element in rec.getCigar().map_err(record_error)?.getCigarElements() {
            let op = element.getOperator();
            let len = element.getLength();
            if !(op.isAlignment() || indels && op.isIndel()) {
                if op.consumesReadBases() {
                    offset = offset.wrapping_add(len)
                }
                if op.consumesReferenceBases() {
                    pos = pos.wrapping_add(len)
                }
                continue;
            }
            // Only aligned bases have a quality and a position each. Take them together as far as
            // the target stays the same. A read with too few qualities fails at the first missing
            // one, unless an earlier base fails for another reason. The offset is negative after
            // clips of more than 2^31 bases, and then the read fails too.
            let mut left = len;
            while left > 0 {
                let (target, same) = PerUnitTargetMetricCollector::overlapsAny(
                    panel.targets,
                    pos,
                    &targets,
                    &mut last,
                );
                let mut run = if op.isAlignment() { left.min(same) } else { 1 };
                let single;
                let qualities = match offset.checked_add(run) {
                    Some(end) if offset >= 0 && end as usize <= bases.len() => {
                        &bases[offset as usize..end as usize]
                    }
                    _ => {
                        run = 1;
                        single = [quality(bases, offset)? as u8];
                        &single
                    }
                };
                let covered = (op != CigarOperator::I).then_some(&mut covered);
                self.bases(qualities, pos, target, covered, paired)?;
                if op.consumesReadBases() {
                    offset = offset.wrapping_add(run);
                }
                if op.consumesReferenceBases() {
                    pos = pos.wrapping_add(run);
                }
                left -= run;
            }
        }
        Ok(())
    }
}
impl TargetRead for PerUnitTargetMetricCollector {
    fn metrics(&mut self) -> &mut TargetMetrics {
        &mut self.metrics
    }
    fn filters(&mut self) -> (&mut CountingAdapterFilter, &mut CountingMapQFilter) {
        (&mut self.adapter, &mut self.mapq)
    }
    fn bases(
        &mut self,
        qualities: &[u8],
        pos: i32,
        target: Option<usize>,
        covered: Option<&mut Vec<usize>>,
        paired: bool,
    ) -> Outcome<()> {
        self.accept_bases(qualities, pos, target, covered, paired)
    }
}

struct PanelIndex {
    all_reads_only: bool,
    targets: Vec<Interval>,
    probes: Vec<Interval>,
    target: Spans,
    probe: Spans,
    clip: bool,
    mapq: i32,
    adapter: CountingAdapterFilter,
    baseq: i32,
}

#[derive(Default)]
struct TargetCounts {
    metrics: TargetMetrics,
    adapter: FilterCounts,
    mapq: FilterCounts,
    runs: Vec<BaseRun>,
    qualities: Vec<u8>,
}
enum BaseRun {
    Duplicate(f64),
    Overlap(f64),
    Off {
        rejected: usize,
        passed: usize,
    },
    On {
        end: usize,
        pos: i32,
        target: usize,
        paired: bool,
        first: bool,
    },
}
struct PendingRead<'a> {
    counts: &'a mut TargetCounts,
    first: bool,
    baseq: i32,
    adapter: &'a mut CountingAdapterFilter,
    mapq: &'a mut CountingMapQFilter,
}
impl TargetRead for PendingRead<'_> {
    fn metrics(&mut self) -> &mut TargetMetrics {
        &mut self.counts.metrics
    }
    fn filters(&mut self) -> (&mut CountingAdapterFilter, &mut CountingMapQFilter) {
        (self.adapter, self.mapq)
    }
    fn bases(
        &mut self,
        qualities: &[u8],
        pos: i32,
        target: Option<usize>,
        _: Option<&mut Vec<usize>>,
        paired: bool,
    ) -> Outcome<()> {
        // The only possible error in accept_bases must precede the next
        // CIGAR operation and the next read, even if this job fails later.
        let Some(target) = target else {
            let passed = qualities
                .iter()
                .filter(|&&q| i32::from(q as i8) >= self.baseq)
                .count();
            self.counts.runs.push(BaseRun::Off {
                rejected: qualities.len() - passed,
                passed,
            });
            return Ok(());
        };
        if qualities.contains(&127) {
            return Err(bounds(127, 127).into());
        }
        self.counts.qualities.extend_from_slice(qualities);
        self.counts.runs.push(BaseRun::On {
            first: std::mem::take(&mut self.first),
            end: self.counts.qualities.len(),
            pos,
            target,
            paired,
        });
        Ok(())
    }
}
impl PanelIndex {
    fn count(&self, reads: &mut Reads) -> NativeResult<Routed<TargetCounts>> {
        let mut rows = Routed::new();
        let mut adapter = self.adapter.clone();
        let mut mapq = CountingMapQFilter::new(self.mapq);
        reads.each_mut(|r| {
            let counts = if self.all_reads_only {
                rows.all_reads(r)?
            } else {
                rows.consecutive(r, TargetCounts::default)?
            };
            PendingRead {
                first: true,
                baseq: self.baseq,
                counts,
                adapter: &mut adapter,
                mapq: &mut mapq,
            }
            .process(
                r,
                ReadPanel {
                    targets: &self.targets,
                    probes: &self.probes,
                    clip: self.clip,
                    no_side_effects: true,
                    indels: false,
                },
                |read| {
                    let query =
                        |index: &Spans| index.overlaps(read.contig, read.start, read.end).collect();
                    (query(&self.target), query(&self.probe))
                },
            )?;
            // Each has at most one term per read. Keep separate terms
            // even when adjacent reads share the same destination.
            let m = &mut counts.metrics;
            if m.PCT_EXC_DUPE != 0. {
                counts
                    .runs
                    .push(BaseRun::Duplicate(std::mem::take(&mut m.PCT_EXC_DUPE)));
            }
            if m.PCT_EXC_OVERLAP != 0. {
                counts
                    .runs
                    .push(BaseRun::Overlap(std::mem::take(&mut m.PCT_EXC_OVERLAP)));
            }
            counts.adapter.add(std::mem::take(adapter.counts_mut()));
            counts.mapq.add(std::mem::take(mapq.counts_mut()));
            Ok(())
        })?;
        Ok(rows)
    }
}
impl TargetMetricsCollector {
    // Equivalence: EQP-METRIC-BATCHES
    pub(super) fn batches(
        &mut self,
        scan: &mut Scan<'_, '_>,
        all_reads_only: bool,
    ) -> NativeResult<()> {
        let c = &self.levels.factory.shared;
        debug_assert!(c.no_side_effects.get() && !c.indels);
        let index = Arc::new(PanelIndex {
            all_reads_only,
            targets: c.targets.clone(),
            probes: c.probes.clone(),
            target: Spans::new(&c.targets, 0),
            probe: Spans::new(&c.probes, c.near.get()),
            clip: c.clip,
            mapq: c.mapq,
            baseq: c.baseq,
            adapter: CountingAdapterFilter::new()?,
        });
        scan.run_with(
            self,
            |_, _| {
                let index = index.clone();
                Some(move |reads: &mut Reads| index.count(reads))
            },
            |this, rows| {
                for (group, read) in rows.iter() {
                    this.levels.accept_group(group, |unit| unit.apply(read))?;
                }
                Ok(())
            },
            |this, r, _| Ok(this.acceptRecord(Rc::new(RefCell::new(r.clone())))?),
        )
    }
}
impl PerUnitTargetMetricCollector {
    // Equivalence: EQP-METRIC-BATCHES
    fn apply(&mut self, read: &TargetCounts) -> Outcome<()> {
        let m = &mut self.metrics;
        let c = &read.metrics;
        m.TOTAL_READS += c.TOTAL_READS;
        m.PF_READS += c.PF_READS;
        m.PF_BASES += c.PF_BASES;
        m.PF_UNIQUE_READS += c.PF_UNIQUE_READS;
        m.PF_UQ_READS_ALIGNED += c.PF_UQ_READS_ALIGNED;
        m.PF_BASES_ALIGNED += c.PF_BASES_ALIGNED;
        m.PF_UQ_BASES_ALIGNED += c.PF_UQ_BASES_ALIGNED;
        m.OFF_PROBE_BASES += c.OFF_PROBE_BASES;
        m.PF_SELECTED_PAIRS += c.PF_SELECTED_PAIRS;
        m.PF_SELECTED_UNIQUE_PAIRS += c.PF_SELECTED_UNIQUE_PAIRS;
        m.ON_PROBE_BASES += c.ON_PROBE_BASES;
        m.NEAR_PROBE_BASES += c.NEAR_PROBE_BASES;
        self.adapter.counts_mut().add(read.adapter);
        self.mapq.counts_mut().add(read.mapq);
        let mut covered = Vec::new();
        let mut start = 0;
        for run in &read.runs {
            match *run {
                BaseRun::Duplicate(n) => self.metrics.PCT_EXC_DUPE += n,
                BaseRun::Overlap(n) => self.metrics.PCT_EXC_OVERLAP += n,
                BaseRun::Off { rejected, passed } => {
                    self.metrics.PCT_EXC_BASEQ += rejected as f64;
                    self.metrics.PCT_EXC_OFF_TARGET += passed as f64;
                }
                BaseRun::On {
                    end,
                    pos,
                    target,
                    first,
                    paired,
                } => {
                    if first {
                        covered.clear();
                    }
                    self.accept_bases(
                        &read.qualities[start..end],
                        pos,
                        Some(target),
                        Some(&mut covered),
                        paired,
                    )?;
                    start = end;
                }
            }
        }
        Ok(())
    }
}
impl PerUnitMetricCollector<Option<RecordRef>> for PerUnitTargetMetricCollector {
    type File = MetricsFile<i32>;
    // Equivalence: EQP-TARGET-COVERAGE
    fn acceptRecord(&mut self, arg: &Option<RecordRef>) -> Outcome<()> {
        let mut inner = arg
            .as_ref()
            .ok_or_else(|| error("java.lang.NullPointerException", "record is null"))?
            .borrow_mut();
        let ctx = self.ctx.clone();
        self.process(
            &mut inner,
            ReadPanel {
                targets: &ctx.targets,
                probes: &ctx.probes,
                clip: ctx.clip,
                no_side_effects: ctx.no_side_effects.get(),
                indels: ctx.indels,
            },
            |read| {
                // Each index was added to the detector with one interval, so none comes twice.
                let overlaps = |index: &OverlapDetector<usize>| {
                    let mut found = Vec::new();
                    index.for_each_overlap(read, |&i| found.push(i));
                    found
                };
                let targets = overlaps(&ctx.target_index);
                let probes = overlaps(&ctx.probe_index);

                (targets, probes)
            },
        )
    }
    fn finish(&mut self) -> Outcome<()> {
        let m = &mut self.metrics;
        m.PCT_PF_READS = m.PF_READS as f64 / m.TOTAL_READS as f64;
        m.PCT_PF_UQ_READS = m.PF_UNIQUE_READS as f64 / m.TOTAL_READS as f64;
        m.PCT_PF_UQ_READS_ALIGNED = m.PF_UQ_READS_ALIGNED as f64 / m.PF_UNIQUE_READS as f64;
        let denominator = (m.ON_PROBE_BASES + m.NEAR_PROBE_BASES + m.OFF_PROBE_BASES) as f64;
        m.PCT_SELECTED_BASES = (m.ON_PROBE_BASES + m.NEAR_PROBE_BASES) as f64 / denominator;
        m.PCT_OFF_PROBE = m.OFF_PROBE_BASES as f64 / denominator;
        m.ON_PROBE_VS_SELECTED =
            m.ON_PROBE_BASES as f64 / (m.ON_PROBE_BASES + m.NEAR_PROBE_BASES) as f64;
        m.MEAN_PROBE_COVERAGE = m.ON_PROBE_BASES as f64 / m.PROBE_TERRITORY as f64;
        m.FOLD_ENRICHMENT = (m.ON_PROBE_BASES as f64 / denominator)
            / (m.PROBE_TERRITORY as f64 / m.GENOME_SIZE as f64);
        let aligned = m.PF_BASES_ALIGNED as f64;
        m.PCT_EXC_DUPE /= aligned;
        m.PCT_EXC_ADAPTER = self.adapter.getFilteredBases() as f64 / aligned;
        m.PCT_EXC_MAPQ = self.mapq.getFilteredBases() as f64 / aligned;
        m.PCT_EXC_BASEQ /= aligned;
        m.PCT_EXC_OVERLAP /= aligned;
        m.PCT_EXC_OFF_TARGET /= aligned;
        self.calculateTargetCoverageMetrics()?;
        self.calculateTheoreticalHetSensitivity()?;
        self.calculateGcMetrics()?;
        self.emitPerBaseCoverageIfRequested()
    }
    fn addMetricsToFile(&mut self, file: Option<&mut Self::File>) -> Outcome<()> {
        let metric = (self.ctx.convert)(&self.metrics)?;
        let out =
            file.ok_or_else(|| error("java.lang.NullPointerException", "MetricsFile is null"))?;
        out.addMetric(metric);
        let h = self.ctx.hist.borrow();
        out.addHistogram(h.high.clone());
        out.addHistogram(h.uncapped.clone());
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMSequenceRecord};
    use std::sync::Arc;

    const BASEQ: i32 = 20;
    const CAP: i32 = 3;

    #[test]
    fn a_target_can_be_too_long_for_an_array() {
        for end in [i32::MAX - 1, i32::MAX] {
            let error = Coverage::new(&Interval::new("c", 1, end), 0).err().unwrap();
            let text = "java.lang.OutOfMemoryError: Requested array size exceeds VM limit";
            assert_eq!(error.toString().to_string(), text);
        }
        // The length of all targets together doesn't count.
        let target = Interval::new("c", 1, 1000);
        assert_eq!(Coverage::new(&target, 0).unwrap().depths.len(), 1000);
    }

    /// What the loop over the bases of a read changes.
    #[derive(Debug, Default, PartialEq)]
    struct Counts {
        low: f64,
        off: f64,
        on: i64,
        paired: i64,
        max_depth: i64,
        capped: Vec<i64>,
        uncapped: Vec<i64>,
        high: Vec<Vec<i32>>,
        unfiltered: Vec<Vec<i32>>,
        reads: Vec<i64>,
    }
    impl Counts {
        fn of(c: &PerUnitTargetMetricCollector) -> Self {
            let depths = |c: &[Coverage]| c.iter().map(|c| c.depths.clone()).collect();
            Self {
                low: c.metrics.PCT_EXC_BASEQ,
                off: c.metrics.PCT_EXC_OFF_TARGET,
                on: c.metrics.ON_TARGET_BASES,
                paired: c.metrics.ON_TARGET_FROM_PAIR_BASES,
                max_depth: c.max_depth,
                capped: c.baseq.to_vec(),
                uncapped: c.uncapped.to_vec(),
                high: depths(&c.high),
                unfiltered: depths(&c.unfiltered),
                reads: c.high.iter().map(|c| c.readCount).collect(),
            }
        }
        /// Java's loop. It returns false if it fails.
        fn java_loop(&mut self, rec: &SAMRecord, targets: &[Interval], indels: bool) -> bool {
            let quals = rec.tryGetBaseQualities().unwrap().unwrap();
            let paired = rec.getReadPairedFlag();
            // `getOverlaps` finds nothing for a read of inserted bases, which ends before its start.
            let (first, last) = (rec.getAlignmentStart(), rec.getAlignmentEnd().unwrap());
            let overlaps =
                |t: &Interval| first <= last && t.getStart() <= last && t.getEnd() >= first;
            let mut covered = std::collections::HashSet::new();
            let (mut offset, mut pos) = (0_i32, rec.getAlignmentStart());
            for element in rec.getCigar().unwrap().getCigarElements() {
                let op = element.getOperator();
                if !(op.isAlignment() || indels && op.isIndel()) {
                    // The body of the loop only adds one to these.
                    if op.consumesReadBases() {
                        offset = offset.wrapping_add(element.getLength());
                    }
                    if op.consumesReferenceBases() {
                        pos = pos.wrapping_add(element.getLength());
                    }
                    continue;
                }
                for _ in 0..element.getLength() {
                    let Some(&q) = usize::try_from(offset).ok().and_then(|i| quals.get(i)) else {
                        return false;
                    };
                    let q = i32::from(q as i8);
                    let inside =
                        |t: &Interval| overlaps(t) && pos >= t.getStart() && pos <= t.getEnd();
                    let on = targets.iter().any(inside);
                    if q < BASEQ {
                        self.low += 1.0;
                    } else if !on {
                        self.off += 1.0;
                    } else {
                        self.on += 1;
                        self.paired += i64::from(paired);
                    }
                    if q > 2 && op != CigarOperator::I && on {
                        for (t, target) in targets.iter().enumerate().filter(|t| inside(t.1)) {
                            let at = (pos - target.getStart()) as usize;
                            self.unfiltered[t][at] += 1;
                            if q == 127 {
                                return false;
                            }
                            self.capped[q as usize] += i64::from(self.unfiltered[t][at] <= CAP);
                            self.uncapped[q as usize] += 1;
                            if q >= BASEQ {
                                self.high[t][at] += 1;
                                self.max_depth = self.max_depth.max(i64::from(self.high[t][at]));
                                self.reads[t] += i64::from(covered.insert(t));
                            }
                        }
                    }
                    offset = offset.wrapping_add(op.consumesReadBases().into());
                    pos = pos.wrapping_add(op.consumesReferenceBases().into());
                }
            }
            true
        }
    }

    #[test]
    fn stretches_of_bases_count_like_single_bases() {
        let mut seed = 11_u32;
        let mut random = |n: usize| {
            seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (seed >> 8) as usize % n
        };
        let header = || {
            let mut header = SAMFileHeader::new();
            let sequence = SAMSequenceRecord::new("chr", 1000).unwrap();
            header.addSequence(sequence).unwrap();
            header
        };
        let shared = Arc::new(header());
        let mut failures = 0;
        for round in 0..300 {
            let mut list = IntervalList::new(header());
            for _ in 0..random(9) {
                let start = 1 + random(400) as i32;
                let interval = Interval::new("chr", start, start + random(60) as i32);
                list.add(interval).unwrap();
            }
            let indels = round % 2 == 0;
            let levels = [MetricAccumulationLevel::ALL_READS];
            let mut collector = TargetMetricsCollector::newWithOptions(
                &levels,
                &[],
                None,
                None,
                None,
                &list,
                &list,
                None,
                0,
                0,
                BASEQ,
                false,
                true,
                indels,
                CAP,
                1,
                |t| Ok(t.to_metric_base()),
            )
            .unwrap();
            let targets = collector.levels.factory.shared.targets.clone();
            let unit = collector.levels.getAllReadsCollector().unwrap();
            let mut expected = Counts::of(&unit.borrow());
            for _ in 0..20 {
                let mut cigar = String::new();
                let mut length = 0;
                for _ in 0..1 + random(6) {
                    let n = 1 + random(50);
                    let op = ['M', 'M', '=', 'X', 'I', 'D', 'N', 'S'][random(8)];
                    length += if matches!(op, 'D' | 'N') { 0 } else { n };
                    cigar.push_str(&format!("{n}{op}"));
                    // So many skipped bases move the position back, perhaps to a former target.
                    if round % 3 == 2 && random(9) == 0 {
                        let back = 2 + random(300) as u32;
                        cigar.push_str(&format!("2147483647N{}N", 2_147_483_649 - back));
                    }
                    // Clips of 2^32 - `back` bases move the offset back.
                    if round % 3 == 1 && random(9) == 0 {
                        let back = 2 + random(60) as u32;
                        cigar.push_str(&format!("2147483647S{}S", 2_147_483_649 - back));
                    }
                }
                // Few reads lack qualities or have one of 127.
                length -= if random(60) == 0 {
                    random(length + 1)
                } else {
                    0
                };
                let top = if random(60) == 0 { 256 } else { 100 };
                let quals: Vec<_> = (0..length).map(|_| random(top) as u8).collect();
                let mut rec = SAMRecord::new(shared.clone());
                rec.setReadName(Some("read"));
                rec.setFlags([0, 65][random(2)]);
                rec.setReferenceName("chr").unwrap();
                rec.setAlignmentStart(1 + random(400) as i32);
                rec.setMappingQuality(60);
                rec.setReadBases(vec![b'A'; length]);
                rec.setBaseQualities(quals);
                rec.setCigarString(cigar.as_str());
                let works = expected.java_loop(&rec, &targets, indels);
                let result = collector.acceptRecord(Rc::new(RefCell::new(rec)));
                assert_eq!(result.is_ok(), works, "{cigar} {result:?}");
                if !works {
                    failures += 1;
                    break;
                }
                assert_eq!(Counts::of(&unit.borrow()), expected, "{cigar}");
            }
        }
        assert!(failures > 50, "{failures}");
    }

    /// A filter counts the alignment blocks of a read that it rejects. If it were the first to
    /// decode them, `filter_error` would give the exception another class.
    #[test]
    fn a_cigar_that_cannot_be_decoded_fails_before_the_filters() {
        use ruhtsjdk::htsjdk::samtools::{BAMRecordCodec, ValidationStringency};
        let header = || {
            let mut header = SAMFileHeader::new();
            let sequence = SAMSequenceRecord::new("chr", 1000).unwrap();
            header.addSequence(sequence).unwrap();
            header
        };
        let mut list = IntervalList::new(header());
        list.add(Interval::new("chr", 1, 100)).unwrap();
        let shared = Arc::new(header());
        let mut record = SAMRecord::new(shared.clone());
        record.setReadName(Some("r"));
        record.setReferenceName("chr").unwrap();
        record.setAlignmentStart(10);
        record.setMappingQuality(0);
        record.setReadBases(b"ACGT".to_vec());
        record.setBaseQualities(vec![30; 4]);
        record.setCigarString("4M");
        let mut bytes = Vec::new();
        let mut codec = BAMRecordCodec::new(shared.clone());
        codec.encodeTo(&mut record, &mut bytes).unwrap();
        // Behind the length, the fixed 32 bytes and "r\0" there is 4 << 4 | 0 for "4M". No operator
        // has the number 9.
        assert_eq!(bytes[38], 0x40);
        bytes[38] |= 9;
        let read = || {
            let read = BAMRecordCodec::decode_spill(&mut &bytes[..], &shared).unwrap();
            let mut read = read.unwrap();
            read.setValidationStringency(ValidationStringency::SILENT);
            read
        };
        let expected = read()
            .getAlignmentBlocks()
            .map(|_| ())
            .map_err(record_error);
        let expected = expected.unwrap_err().to_string();
        assert!(!expected.starts_with("picard."), "{expected}");
        let mut collector = TargetMetricsCollector::newWithOptions(
            &[MetricAccumulationLevel::ALL_READS],
            &[],
            None,
            None,
            None,
            &list,
            &list,
            None,
            0,
            20,
            BASEQ,
            false,
            true,
            false,
            CAP,
            1,
            |t| Ok(t.to_metric_base()),
        )
        .unwrap();
        let result = collector.acceptRecord(Rc::new(RefCell::new(read())));
        assert_eq!(result.unwrap_err().to_string(), expected);
    }

    /// A base quality counts only while the depth at its position is at most COVERAGE_CAP. So the
    /// reads of a batch must keep their order even if the read groups take turns.
    #[test]
    fn read_groups_in_turn_keep_the_order_below_the_cap() {
        use crate::helpers::{hts_records::AlignmentIo, progress::progress_logger};
        use ruhtsjdk::htsjdk::samtools::{SAMTagValue, SamReader};
        let path = std::env::temp_dir().join(format!("target-cap-{}.bam", std::process::id()));
        let input = path.to_str().unwrap();
        let io = AlignmentIo {
            policy: "SILENT".into(),
            ..AlignmentIo::default()
        };
        let header = || {
            let mut header = SAMFileHeader::new();
            let sequence = SAMSequenceRecord::new("chr", 1000).unwrap();
            header.addSequence(sequence).unwrap();
            header
        };
        let mut shared = header();
        let groups = ["a", "b"].map(SAMReadGroupRecord::new);
        shared.setReadGroups(groups.iter().cloned());
        let shared = Arc::new(shared);
        let mut list = IntervalList::new(header());
        list.add(Interval::new("chr", 50, 59)).unwrap();
        // The first read is outside the target. It goes the serial way, the others are a batch.
        let reads = [(1, "a", 35), (50, "a", 30), (50, "b", 40), (50, "a", 20)];
        let mut writer = io.writer(shared.clone(), true, input).unwrap();
        let mut records = Vec::new();
        for (start, group, quality) in reads {
            let mut rec = SAMRecord::new(shared.clone());
            rec.setReadName(Some("r"));
            rec.setReferenceName("chr").unwrap();
            rec.setAlignmentStart(start);
            rec.setMappingQuality(60);
            rec.setReadBases(vec![b'A'; 10]);
            rec.setBaseQualities(vec![quality; 10]);
            rec.setCigarString("10M");
            rec.setAttribute("RG", SAMTagValue::String(group.into()))
                .unwrap();
            records.push(rec.clone());
            writer.addAlignment(rec).unwrap();
        }
        writer.close().unwrap();
        for (cap, counted) in [(1, vec![30]), (2, vec![30, 40]), (3, vec![20, 30, 40])] {
            let count = |batched: bool| {
                let mut collector = TargetMetricsCollector::newWithOptions(
                    &[
                        MetricAccumulationLevel::ALL_READS,
                        MetricAccumulationLevel::READ_GROUP,
                    ],
                    &groups,
                    None,
                    None,
                    None,
                    &list,
                    &list,
                    None,
                    0,
                    0,
                    BASEQ,
                    false,
                    true,
                    false,
                    cap,
                    1,
                    |t| Ok(t.to_metric_base()),
                )
                .unwrap();
                if batched {
                    let mut reader = io.reader(input).unwrap();
                    let mut scan = Scan {
                        records: &mut reader.iterator().unwrap(),
                        walker: &mut None,
                        progress: &mut progress_logger("test", 1_000_000, "Processed", "records"),
                        stop_after: 0,
                        all_records: true,
                    };
                    collector.batches(&mut scan, false).unwrap();
                } else {
                    for rec in &records {
                        let rec = Rc::new(RefCell::new(rec.clone()));
                        collector.acceptRecord(rec).unwrap();
                    }
                }
                let unit = collector.levels.getAllReadsCollector().unwrap();
                Counts::of(&unit.borrow())
            };
            let counts = count(true);
            assert_eq!(counts, count(false));
            let expected = (0..127).map(|q| 10 * i64::from(counted.contains(&q)));
            assert!(expected.eq(counts.capped), "{cap}");
        }
        std::fs::remove_file(path).unwrap();
    }
}
