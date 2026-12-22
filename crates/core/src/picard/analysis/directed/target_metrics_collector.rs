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
    AlignmentBlock, CigarOperator, SAMReadGroupRecord, SAMRecord, SAMRecordError, SAMUtils,
    metrics::{MetricBase, MetricsFile},
    reference::ReferenceSequenceFile,
    util::{
        FormatUtil, Histogram, IOUtil, Interval, IntervalList, OverlapDetector, QualityUtil,
        SequenceUtil, StringUtil,
    },
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    cell::{Cell, Ref, RefCell},
    collections::HashSet,
    fs::File,
    io::{BufWriter, Write},
    path::PathBuf,
    rc::Rc,
};
pub const NEAR_PROBE_DISTANCE_DEFAULT: i32 = 250;
pub type Convert = fn(&TargetMetrics) -> JResult<MetricBase>;
fn error(class: &'static str, message: impl Into<String>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into().into()),
    }
}
fn picard(message: impl Into<String>) -> JavaException {
    error("picard.PicardException", message)
}
fn io_failure(e: impl std::fmt::Display) -> JavaException {
    error("htsjdk.samtools.util.RuntimeIOException", e.to_string())
}
fn bad_index(i: i32, len: usize) -> JavaException {
    error(
        "java.lang.ArrayIndexOutOfBoundsException",
        format!("Index {i} out of bounds for length {len}"),
    )
}
fn record_error(e: SAMRecordError) -> JavaException {
    JavaException {
        class: e.className(),
        message: e.getMessageOrNull().map(Into::into),
    }
}
fn quality(bases: &[u8], i: i32) -> JResult<i32> {
    bases
        .get(i as usize)
        .map(|&q| i32::from(q as i8))
        .ok_or_else(|| bad_index(i, bases.len()))
}
#[derive(Debug, Clone)]
pub struct Coverage {
    pub interval: Interval,
    depths: Vec<i32>,
    pub readCount: i64,
}
impl Coverage {
    pub fn new(i: &Interval, padding: i32) -> JResult<Self> {
        let len = i.length().wrapping_add(padding.wrapping_mul(2));
        if len < 0 {
            return Err(error(
                "java.lang.NegativeArraySizeException",
                len.to_string(),
            ));
        }
        Ok(Self {
            interval: i.clone(),
            depths: vec![0; len as usize],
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
    pub fn getDepths(&self) -> &[i32] {
        &self.depths
    }
    pub fn getDepthsMut(&mut self) -> &mut [i32] {
        &mut self.depths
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
fn detector(input: &[Interval], distance: i32) -> JResult<OverlapDetector<usize>> {
    let mut index = OverlapDetector::new(distance.wrapping_neg(), 0);
    index
        .addAll(&(0..input.len()).collect::<Vec<_>>(), input)
        .map_err(picard)?;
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
    pub fn convertMetric(&self, target: &TargetMetrics) -> JResult<MetricBase> {
        (self.levels.factory.shared.convert)(target)
    }
    pub fn getNumBasesPassingMinimumBaseQuality(
        record: &SAMRecord,
        block: &AlignmentBlock,
        min: i32,
    ) -> JResult<i32> {
        let start = block.getReadStart();
        let end = start.wrapping_add(block.getLength()).wrapping_sub(1);
        let qualities = record.getBaseQualities().unwrap_or_default();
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
    ) -> JResult<()> {
        let (keys, outputs) = match (target_keys, output_keys) {
            (None, Some(v)) => {
                return Err(picard(format!(
                    "Target keys is null but output keys == {}",
                    v.join(",")
                )));
            }
            (Some(v), None) => {
                return Err(picard(format!(
                    "Output keys is null but target keys == {}",
                    v.join(",")
                )));
            }
            (Some(a), Some(b)) if a.len() != b.len() => {
                return Err(picard(format!(
                    "Target keys and output keys do not have the same length: targetKeys == ({}) outputKeys == ({})",
                    a.join(","),
                    b.join(",")
                )));
            }
            (Some(a), Some(b)) => (a, b),
            _ => (&[] as &[&str], &[] as &[&str]),
        };
        let row = target.to_metric_base();
        for field in row.fields() {
            if M::FIELD_NAMES.contains(&field.name.as_str()) {
                out.set_field(&field.name, &field.value).map_err(|_| {
                    picard(format!(
                        "Exception while copying targetMetrics to {}",
                        M::CLASS
                    ))
                })?;
            }
        }
        for (&src, &dst) in keys.iter().zip(outputs) {
            let failure = || {
                picard(format!(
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
    ) -> JResult<Self> {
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
    ) -> JResult<Self> {
        let probe_vec = probes.uniqued().map_err(picard)?.getIntervals().to_vec();
        let probe_index = detector(&probe_vec, near)?;
        let target_vec = targets.uniqued().map_err(picard)?.getIntervals().to_vec();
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
                    .map_err(|e| error(e.getClassName(), e.getMessage().unwrap_or_default()))?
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
    ) -> JResult<PerUnitTargetMetricCollector> {
        let mut child = PerUnitTargetMetricCollector::new(ctx.clone(), sample, library, group)?;
        if let Some(name) = &ctx.name {
            child.setBaitSetName(Some(name.to_owned()))
        }
        Ok(child)
    }
    pub fn makeAllReadCollector(ctx: &Rc<PanelContext>) -> JResult<PerUnitTargetMetricCollector> {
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
    pub fn acceptRecord(&mut self, rec: RecordRef) -> JResult<()> {
        self.levels.acceptRecord(Some(rec), None)
    }
    pub fn finish(&mut self) -> JResult<()> {
        self.levels.finish()
    }
    pub fn addAllLevelsToFile(&mut self, out: &mut MetricsFile<i32>) -> JResult<()> {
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
    ) -> JResult<Self::Arg> {
        Ok(SAMRecordMultiLevelCollector::makeArg(r, reference))
    }
    fn makeChildCollector(
        &mut self,
        s: Option<&str>,
        l: Option<&str>,
        r: Option<&str>,
    ) -> JResult<Option<ChildRef<Self::Child>>> {
        Ok(Some(Rc::new(RefCell::new(
            TargetMetricsCollector::makeChildCollector(&self.shared, s, l, r)?,
        ))))
    }
    fn makeAllReadCollector(&mut self) -> JResult<Option<ChildRef<Self::Child>>> {
        Ok(Some(Rc::new(RefCell::new(
            TargetMetricsCollector::makeAllReadCollector(&self.shared)?,
        ))))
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
    ) -> JResult<Self> {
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
            .collect::<JResult<Vec<_>>>()?;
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
    fn overlapsAny(&self, pos: i32, indices: &HashSet<usize>) -> Option<usize> {
        indices
            .iter()
            .copied()
            .find(|&i| Self::overlapsInterval(pos, &self.ctx.targets[i]))
    }
    fn overlapsInterval(pos: i32, i: &Interval) -> bool {
        pos >= i.getStart() && pos <= i.getEnd()
    }
    fn calculateTargetCoverageMetrics(&mut self) -> JResult<()> {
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
            return Err(picard(
                "the number of target bases with at least 0x coverage does not equal the number of target bases",
            ));
        }
        m.MEAN_TARGET_COVERAGE = total as f64 / m.TARGET_TERRITORY as f64;
        m.MEDIAN_TARGET_COVERAGE = h.getMedian().map_err(picard)?;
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
    fn calculateTheoreticalHetSensitivity(&mut self) -> JResult<()> {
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
            != h.depth.getSum().map_err(picard)?
        {
            return Err(picard(
                "numbers of bases in the base quality histogram and the coverage histogram are not equal",
            ));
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
    fn emitPerBaseCoverageIfRequested(&self) -> JResult<()> {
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
    fn calculateGcMetrics(&mut self) -> JResult<()> {
        let Some(gc) = self.ctx.gc.as_ref() else {
            return Ok(());
        };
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
impl PerUnitMetricCollector<Option<RecordRef>> for PerUnitTargetMetricCollector {
    type File = MetricsFile<i32>;
    fn acceptRecord(&mut self, arg: &Option<RecordRef>) -> JResult<()> {
        let mut inner = arg
            .as_ref()
            .ok_or_else(|| error("java.lang.NullPointerException", "record is null"))?
            .borrow_mut();
        let r = &mut *inner;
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
        let m = &mut self.metrics;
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
        let interval = Interval::new(
            r.getReferenceName(),
            r.getAlignmentStart(),
            r.getAlignmentEnd().map_err(record_error)?,
        );
        let ctx = &self.ctx;
        let targets = ctx.target_index.getOverlaps(&interval);
        let probes = ctx.probe_index.getOverlaps(&interval);
        if probes.is_empty() {
            m.OFF_PROBE_BASES += aligned;
        } else {
            if paired && r.getFirstOfPairFlag().map_err(record_error)? {
                m.PF_SELECTED_PAIRS += 1;
                m.PF_SELECTED_UNIQUE_PAIRS += i64::from(unique);
            }
            let mut on = 0i64;
            for n in probes {
                let bait = &ctx.probes[n];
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
        let filter_error = |e: Box<dyn std::error::Error>| {
            e.downcast::<JavaException>()
                .map(|e| *e)
                .unwrap_or_else(|e| picard(e.to_string()))
        };
        if self.adapter.filterOut(r).map_err(filter_error)?
            || self.mapq.filterOut(r).map_err(filter_error)?
        {
            return Ok(());
        }
        let clipped;
        let saved;
        let rec: &SAMRecord;
        let bases: &[u8];
        if ctx.clip {
            let n = SAMUtils::getNumOverlappingAlignedBasesToClip(r)
                .map_err(|e| error(e.className(), e.getMessage()))?;
            // Java captures the original array before clipping, including when clipping mutates the argument.
            saved = (n > 0).then(|| r.getBaseQualities().unwrap_or_default().to_vec());
            clipped = SAMUtils::clipOverlappingAlignedBasesBy(r, n, ctx.no_side_effects.get())
                .map_err(|e| error(e.className(), e.getMessage()))?;
            m.PCT_EXC_OVERLAP += n as f64;
            if clipped.getReadUnmappedFlag() {
                return Ok(());
            }
            rec = clipped.as_ref();
            bases = saved
                .as_deref()
                .unwrap_or_else(|| rec.getBaseQualities().unwrap_or_default());
        } else {
            rec = r;
            bases = r.getBaseQualities().unwrap_or_default();
        }
        let mut counted = None;
        let mut offset = 0i32;
        let mut pos = rec.getAlignmentStart();
        for element in rec.getCigar().map_err(record_error)?.getCigarElements() {
            let op = element.getOperator();
            let len = element.getLength();
            if !(op.isAlignment() || ctx.indels && op.isIndel()) {
                if op.consumesReadBases() {
                    offset = offset.wrapping_add(len)
                }
                if op.consumesReferenceBases() {
                    pos = pos.wrapping_add(len)
                }
                continue;
            }
            for _ in 0..len {
                let q = quality(bases, offset)?;
                let high = q >= ctx.baseq;
                let hit = self.overlapsAny(pos, &targets);
                if !high {
                    self.metrics.PCT_EXC_BASEQ += 1.0;
                } else if hit.is_none() {
                    self.metrics.PCT_EXC_OFF_TARGET += 1.0;
                } else {
                    self.metrics.ON_TARGET_BASES += 1;
                    self.metrics.ON_TARGET_FROM_PAIR_BASES += i64::from(paired);
                }
                if q > 2
                    && op != CigarOperator::I
                    && let Some(index) = hit
                {
                    let j = pos - ctx.targets[index].getStart();
                    let uf = &mut self.unfiltered[index];
                    uf.addBase(j);
                    if q >= 127 {
                        return Err(bad_index(q, 127));
                    }
                    if uf.depths[j as usize] <= ctx.cap {
                        self.baseq[q as usize] += 1
                    }
                    self.uncapped[q as usize] += 1;
                    if high {
                        let h = &mut self.high[index];
                        h.addBase(j);
                        self.max_depth = self.max_depth.max(i64::from(h.depths[j as usize]));
                        // The targets are uniqued and reference positions are monotone.
                        if counted != Some(index) {
                            h.incrementReadCount();
                            counted = Some(index);
                        }
                    }
                }
                offset = offset.wrapping_add(i32::from(op.consumesReadBases()));
                pos = pos.wrapping_add(i32::from(op.consumesReferenceBases()));
            }
        }
        Ok(())
    }
    fn finish(&mut self) -> JResult<()> {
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
    fn addMetricsToFile(&mut self, file: Option<&mut Self::File>) -> JResult<()> {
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
