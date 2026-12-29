//! Native flow yield and cycle histograms from CollectQualityYieldMetricsFlow.java.
use super::single_pass_sam_program::{
    self, BatchProgram, Collectors, Plan, SinglePassCollector, SinglePassSamProgram, Totals,
};
use crate::helpers::{exceptions, lifecycle};
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    flow::{
        flow_based_argument_collection::FlowBasedArgumentCollection,
        flow_based_key_codec::FlowBasedKeyCodec, flow_based_read::FlowBasedRead,
    },
    util::series_stats::SeriesStats,
};
use ruhtsjdk::htsjdk::samtools::{
    PackedRecords, RecordUnpacker, SAMFileHeader, SAMRecord,
    metrics::{MetricBase, MetricField, MetricsFile},
    reference::ReferenceSequence,
    util::{
        Histogram, IOUtil,
        held_messages::{self, HeldMessage, Hold},
        parallelism::{self, Ordered},
    },
};
use rupicard_jdk::java::lang::math::{log10, round_f64};
use std::sync::Arc;
const BEAN: &str = "picard.analysis.CollectQualityYieldMetricsFlow$QualityYieldMetricsFlow";
const CYCLE_LENGTH: usize = 4;
const MIN_QUAL: i64 = 0;
const MAX_QUAL: i64 = 100;
#[derive(Default, Debug)]
pub struct QualityYieldMetricsFlow {
    pub total_reads: i64,
    pub pf_reads: i64,
    pub mean_pf_read_number_of_flows: i32,
    pub pf_flows: i64,
    pub pf_q20_flows: i64,
    pub pct_pf_q20_flows: f64,
    pub pf_q30_flows: i64,
    pub pct_pf_q30_flows: f64,
    pub pf_q20_equivalent_yield: i64,
}
#[allow(non_snake_case)]
impl QualityYieldMetricsFlow {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn calculateDerivedFields(&mut self) {
        self.mean_pf_read_number_of_flows = if self.pf_reads == 0 {
            0
        } else {
            self.pf_flows.wrapping_div(self.pf_reads) as i32
        };
        let fraction = |n: i64| {
            if self.pf_flows == 0 {
                0.
            } else {
                n as f64 / self.pf_flows as f64
            }
        };
        self.pct_pf_q20_flows = fraction(self.pf_q20_flows);
        self.pct_pf_q30_flows = fraction(self.pf_q30_flows);
    }
    pub fn merge(&mut self, other: &dyn std::any::Any) -> NativeResult<&mut Self> {
        let other = other.downcast_ref::<Self>().ok_or_else(|| {
            exceptions::error(
                "picard.PicardException",
                "Only objects of the same type can be merged",
            )
        })?;
        self.total_reads = self.total_reads.wrapping_add(other.total_reads);
        self.pf_reads = self.pf_reads.wrapping_add(other.pf_reads);
        self.pf_flows = self.pf_flows.wrapping_add(other.pf_flows);
        self.pf_q20_flows = self.pf_q20_flows.wrapping_add(other.pf_q20_flows);
        self.pf_q30_flows = self.pf_q30_flows.wrapping_add(other.pf_q30_flows);
        self.pf_q20_equivalent_yield = self
            .pf_q20_equivalent_yield
            .wrapping_add(other.pf_q20_equivalent_yield);
        self.calculateDerivedFields();
        Ok(self)
    }
}
struct FlowHistogram {
    counts: [i64; MAX_QUAL as usize + 1],
    cycles: Vec<SeriesStats>,
}
impl FlowHistogram {
    fn new() -> Self {
        Self {
            counts: [0; MAX_QUAL as usize + 1],
            cycles: Vec::new(),
        }
    }
    fn bins(&self) -> Histogram<i32> {
        let mut bins = Histogram::withLabels("KEY", "QUAL_COUNT");
        for (score, &n) in (0..).zip(&self.counts) {
            if n != 0 {
                bins.incrementBy(score, n as f64);
            }
        }
        bins
    }
    /// Adds the scores of a read, and those of each cycle to the cycle in the order of the flows.
    fn add(&mut self, scores: &[u8], reverse: bool) {
        for &q in scores {
            self.counts[usize::from(q)] += 1;
        }
        let count = scores.len().div_ceil(CYCLE_LENGTH);
        if self.cycles.len() < count {
            self.cycles.resize_with(count, SeriesStats::new);
        }
        for (cycle, scores) in scores.chunks(CYCLE_LENGTH).enumerate() {
            let sum: i32 = scores.iter().map(|&q| i32::from(q)).sum();
            let id = if reverse { count - 1 - cycle } else { cycle };
            self.cycles[id].add(f64::from(sum) / scores.len() as f64);
        }
    }
}
pub struct QualityYieldMetricsCollectorFlow {
    secondary: bool,
    supplementary: bool,
    args: FlowBasedArgumentCollection,
    metrics: QualityYieldMetricsFlow,
    hist: Option<FlowHistogram>,
    // In a job, the scores of each read and whether it is reversed. The caller adds them to the
    // histogram, as a sum of thirds depends on the order.
    reads: Option<Vec<(Vec<u8>, bool)>>,
    small_matrices: bool,
    warnings: Option<Vec<String>>,
    scores: Box<Scores>,
}
// Equivalence: EQP-FLOW-SCORES
/// The scores of error probabilities. Most flows have one of a few.
struct Scores([(u64, u8); 1024]);
impl Scores {
    fn of(&mut self, p: f64, warn: impl FnOnce(String) -> NativeResult<()>) -> NativeResult<u8> {
        if p == 0. {
            warn("zero errorProb on".into())?;
            return Ok(MAX_QUAL as u8);
        }
        let bits = p.to_bits();
        let slot = &mut self.0[(bits.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 54) as usize];
        if slot.0 != bits {
            let q = round_f64(-10. * log10(p));
            let score = q.clamp(MIN_QUAL, MAX_QUAL);
            if q != score {
                warn(format!("qual {q} is out of range on"))?;
                return Ok(score as u8);
            }
            *slot = (bits, score as u8);
        }
        Ok(slot.1)
    }
}
#[allow(non_snake_case)]
impl QualityYieldMetricsCollectorFlow {
    pub fn new(secondary: bool, supplementary: bool, args: FlowBasedArgumentCollection) -> Self {
        Self {
            secondary,
            supplementary,
            args,
            metrics: QualityYieldMetricsFlow::new(),
            hist: None,
            reads: None,
            small_matrices: false,
            warnings: None,
            scores: Box::new(Scores([(0, 0); 1024])),
        }
    }
    pub fn acceptRecord(
        &mut self,
        rec: &SAMRecord,
        _reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        if rec.getReadLength() == 0
            || (!self.secondary && rec.isSecondaryAlignment())
            || (!self.supplementary && rec.getSupplementaryAlignmentFlag())
        {
            return Ok(());
        }
        let m = &mut self.metrics;
        m.total_reads = m.total_reads.wrapping_add(1);
        if rec.getReadFailsVendorQualityCheckFlag() {
            return Ok(());
        }
        let info = FlowBasedKeyCodec::getReadGroupInfo(
            rec.getHeader().ok_or_else(|| {
                exceptions::error("java.lang.NullPointerException", "record header is null")
            })?,
            rec,
        )?;
        if !info.is_flow_platform {
            return Err(exceptions::error(
                "picard.PicardException",
                "Reads should originate from a flow based platform",
            )
            .into());
        }
        let read = FlowBasedRead::new(rec, info.flow_order.as_deref(), info.max_class, self.args)?;
        m.pf_reads = m.pf_reads.wrapping_add(1);
        m.pf_flows = m.pf_flows.wrapping_add(i64::from(read.getNFlows()));
        let quals = Self::getFlowQualities(&read, rec, &mut self.warnings, &mut self.scores)?;
        for &q in &quals {
            m.pf_q20_equivalent_yield = m.pf_q20_equivalent_yield.wrapping_add(i64::from(q));
            m.pf_q20_flows = m.pf_q20_flows.wrapping_add(i64::from(q >= 20));
            m.pf_q30_flows = m.pf_q30_flows.wrapping_add(i64::from(q >= 30));
        }
        if self.hist.is_some() || self.reads.is_some() {
            let count = (quals.len() as f32 / CYCLE_LENGTH as f32).ceil() as usize;
            if count < quals.len().div_ceil(CYCLE_LENGTH) {
                return Err(exceptions::without_message(
                    "java.lang.ArrayIndexOutOfBoundsException",
                )
                .into());
            }
        }
        let reverse = rec.getReadNegativeStrandFlag();
        if let Some(hist) = &mut self.hist {
            hist.add(&quals, reverse);
        } else if let Some(reads) = &mut self.reads {
            reads.push((quals, reverse));
        }
        Ok(())
    }
    fn getFlowQualities(
        read: &FlowBasedRead<'_>,
        record: &SAMRecord,
        warnings: &mut Option<Vec<String>>,
        scores: &mut Scores,
    ) -> NativeResult<Vec<u8>> {
        // Neither of the two happens with a proper read.
        let mut warn = |text: String| -> NativeResult<()> {
            let name = record.tryGetReadName()?.unwrap_or("null");
            if let Some(messages) = warnings {
                messages.push(format!("{name}: {text}"));
            } else {
                lifecycle::log("CollectQualityYieldMetricsFlow").warn([name, ": ", &text]);
            }
            Ok(())
        };
        Self::computeErrorProb(read)
            .enumerate()
            .map(|(flow, p)| scores.of(p, |text| warn(format!("{text} flow: {flow}"))))
            .collect()
    }
    fn computeErrorProb(read: &FlowBasedRead<'_>) -> impl Iterator<Item = f64> {
        let (sums, called) = read.sums_and_called();
        sums.into_iter().zip(called).map(|(sum, p)| 1. - p / sum)
    }
    pub fn finish(&mut self) {
        self.metrics.pf_q20_equivalent_yield /= 20;
        self.metrics.calculateDerivedFields();
    }
    pub fn addMetricsToFile(&self, file: &mut MetricsFile<i32>) {
        let m = &self.metrics;
        file.addMetric(MetricBase::withFields(
            BEAN,
            vec![
                MetricField::new("TOTAL_READS", m.total_reads),
                MetricField::new("PF_READS", m.pf_reads),
                MetricField::new(
                    "MEAN_PF_READ_NUMBER_OF_FLOWS",
                    m.mean_pf_read_number_of_flows,
                ),
                MetricField::new("PF_FLOWS", m.pf_flows),
                MetricField::new("PF_Q20_FLOWS", m.pf_q20_flows),
                MetricField::new("PCT_PF_Q20_FLOWS", m.pct_pf_q20_flows),
                MetricField::new("PF_Q30_FLOWS", m.pf_q30_flows),
                MetricField::new("PCT_PF_Q30_FLOWS", m.pct_pf_q30_flows),
                MetricField::new("PF_Q20_EQUIVALENT_YIELD", m.pf_q20_equivalent_yield),
            ],
        ));
    }
    pub fn addHistograms(&self, file: &mut MetricsFile<i32>) {
        if let Some(hist) = &self.hist {
            let mut columns = [
                "MEAN_CYCLE_QUAL",
                "MEDIAN_CYCLE_QUAL",
                "Q25_CYCLE_QUAL",
                "Q75_CYCLE_QUAL",
            ]
            .map(|name| Histogram::withLabels("KEY", name));
            for (i, series) in hist.cycles.iter().enumerate() {
                for (h, v) in columns.iter_mut().zip([
                    series.getMean(),
                    series.getMedian(),
                    series.getPercentile(25.),
                    series.getPercentile(75.),
                ]) {
                    h.incrementBy(i as i32, v);
                }
            }
            for h in columns {
                file.addHistogram(h);
            }
        }
    }
}
pub struct CollectQualityYieldMetricsFlow<'a> {
    pub output: &'a str,
    pub headers: MetricsFile<i32>,
    pub args: FlowBasedArgumentCollection,
    pub secondary: bool,
    pub supplementary: bool,
    pub histogram: bool,
    pub collector: Option<QualityYieldMetricsCollectorFlow>,
}
impl BatchProgram for CollectQualityYieldMetricsFlow<'_> {
    // Equivalence: EQP-METRIC-BATCHES
    fn plan(&mut self, _reference: Option<&Arc<ReferenceSequence>>) -> Option<Plan> {
        let mut local =
            QualityYieldMetricsCollectorFlow::new(self.secondary, self.supplementary, self.args);
        local.reads = self.histogram.then(Vec::new);
        Some(Plan::new(
            move || Ok(local),
            |c, r| c.acceptRecord(r, None),
            |c| Totals::Flow(c.metrics, c.reads.unwrap_or_default()),
        ))
    }
    // Equivalence: EQP-METRIC-BATCHES
    fn merge(&mut self, counts: single_pass_sam_program::Counts) -> NativeResult<()> {
        let Totals::Flow(metrics, reads) = counts.0 else {
            unreachable!("plan and owner agree")
        };
        let c = self.collector.as_mut().expect("set up");
        c.metrics.merge(&metrics)?;
        if let Some(hist) = &mut c.hist {
            reads
                .iter()
                .for_each(|(scores, reverse)| hist.add(scores, *reverse));
        }
        Ok(())
    }
}
#[allow(non_snake_case)]
impl SinglePassCollector for CollectQualityYieldMetricsFlow<'_> {
    fn batch_program(&mut self) -> Option<&mut dyn BatchProgram> {
        let small = self.collector.as_ref()?.small_matrices;
        small.then_some(self)
    }
    fn usesNoRefReads(&self) -> bool {
        true
    }
    fn onlyReads(&self) -> bool {
        true
    }
    fn setup(&mut self, header: &SAMFileHeader, _input: &str) -> NativeResult<()> {
        IOUtil::assertFileIsWritable(self.output)?;
        let mut c =
            QualityYieldMetricsCollectorFlow::new(self.secondary, self.supplementary, self.args);
        c.hist = self.histogram.then(FlowHistogram::new);
        // Do not multiply a large matrix by the number of workers.
        // Leave actual header validation to the first eligible read.
        c.small_matrices = header.getReadGroups().iter().all(|group| {
            group.getFlowOrder().is_none_or(|order| {
                // Some headers spell out all cycles. An exact repeat
                // has the same bound on the gap between two occurrences
                // of a base. The codec still receives the full order.
                let order = order.as_bytes();
                order.len() <= 8
                    || (order.len().is_multiple_of(CYCLE_LENGTH)
                        && order[CYCLE_LENGTH..] == order[..order.len() - CYCLE_LENGTH])
            }) && group
                .getAttribute(FlowBasedRead::MAX_CLASS_READ_GROUP_TAG)
                .is_none_or(|s| s.parse::<u32>().is_ok_and(|v| v <= 32))
        });
        self.collector = Some(c);
        Ok(())
    }
    fn acceptRead(
        &mut self,
        record: &SAMRecord,
        reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        self.collector
            .as_mut()
            .ok_or("Collector not initialized")?
            .acceptRecord(record, reference)
    }
    fn finish(&mut self) -> NativeResult<()> {
        let c = self.collector.as_mut().ok_or("Collector not initialized")?;
        c.finish();
        c.addMetricsToFile(&mut self.headers);
        if let Some(hist) = &c.hist {
            self.headers.addHistogram(hist.bins());
            c.addHistograms(&mut self.headers);
        }
        Ok(self
            .headers
            .writeFile(self.output)
            .map_err(|e| exceptions::metrics_file(self.output, e))?)
    }
}

// Equivalence: EQP-FLOW-BATCHES
// A collector of the single-pass driver. Only the additive counters can
// be merged this way. Keep the ordered floating-point histograms serial.
struct FlowJobs<'a, 'b> {
    output: &'a mut CollectQualityYieldMetricsFlow<'b>,
    input: PackedRecords,
    jobs: Ordered<Counts>,
    held: Option<Hold>,
    failed: bool,
    bases: usize,
    #[cfg(test)]
    batched: usize,
}
struct Counts {
    metrics: QualityYieldMetricsFlow,
    warnings: Vec<String>,
    error: Option<Box<dyn std::error::Error + Send + Sync>>,
}
impl CollectQualityYieldMetricsFlow<'_> {
    pub fn run(&mut self, scan: &SinglePassSamProgram<'_>) -> NativeResult<()> {
        if self.histogram
            || parallelism::threads() == 1
            || scan.io.policy == "LENIENT"
            || !std::path::Path::new(scan.input).is_file()
            || !scan.input.ends_with(".sam")
        {
            return scan.doWork(self);
        }
        scan.makeItSo(&mut FlowJobs {
            output: self,
            input: PackedRecords::new(),
            jobs: Ordered::new(),
            held: None,
            failed: false,
            bases: 0,
            #[cfg(test)]
            batched: 0,
        })
    }
}

impl FlowJobs<'_, '_> {
    fn take(&mut self) -> NativeResult<()> {
        if let Some(result) = self.jobs.take() {
            for warning in result.warnings {
                if let Some(line) = lifecycle::log("CollectQualityYieldMetricsFlow").message(
                    ruhtsjdk::htsjdk::samtools::util::LogLevel::WARNING,
                    [warning],
                ) {
                    line.print()
                }
            }
            if let Some(error) = result.error {
                self.failed = true;
                return Err(error);
            }
            self.output
                .collector
                .as_mut()
                .expect("setup")
                .metrics
                .merge(&result.metrics)?;
        }
        Ok(())
    }
    // Equivalence: EQP-FLOW-BATCHES
    fn submit(&mut self) -> NativeResult<()> {
        if self.input.is_empty() {
            return Ok(());
        }
        if self.jobs.len() >= parallelism::threads().min(6) {
            self.take()?
        }
        let batch = std::mem::take(&mut self.input);
        self.bases = 0;
        #[cfg(test)]
        {
            self.batched += batch.len();
        }
        let (secondary, supplementary, args) = (
            self.output.secondary,
            self.output.supplementary,
            self.output.args,
        );
        self.jobs.submit(move || {
            let mut local = QualityYieldMetricsCollectorFlow::new(secondary, supplementary, args);
            local.warnings = Some(Vec::new());
            let mut unpacker = RecordUnpacker::new();
            let result = (0..batch.len())
                .try_for_each(|i| local.acceptRecord(unpacker.unpack(&batch, i), None));
            let error = result
                .err()
                .map(|e| -> Box<dyn std::error::Error + Send + Sync> {
                    match exceptions::throwable(&*e) {
                        Some(t) => t.into(),
                        None => e.to_string().into(),
                    }
                });
            Counts {
                metrics: local.metrics,
                warnings: local.warnings.unwrap_or_default(),
                error,
            }
        });
        Ok(())
    }
    fn drain(&mut self) -> NativeResult<()> {
        self.submit()?;
        while !self.jobs.is_empty() {
            self.take()?
        }
        Ok(())
    }
    // Reader and progress lines are barriers. Issue them only after
    // preceding collectors and their warnings, or discard on failure.
    fn messages(&mut self, ending: bool) -> NativeResult<()> {
        let messages = self.held.as_ref().map(Hold::take).unwrap_or_default();
        if ending || !messages.is_empty() {
            self.drain()?;
            let warnings = self.held.as_ref().map(Hold::take).unwrap_or_default();
            warnings
                .into_iter()
                .chain(messages)
                .for_each(HeldMessage::print);
        }
        Ok(())
    }
}
impl Collectors for FlowJobs<'_, '_> {
    fn setup(&mut self, header: &Arc<SAMFileHeader>, input: &str) -> NativeResult<bool> {
        self.output.setup(header, input)?;
        self.held = Some(held_messages::hold());
        Ok(true)
    }
    fn accept(&mut self, r: SAMRecord, reference: Option<&ReferenceSequence>) -> NativeResult<()> {
        self.messages(false)?;
        let bases = r.getReadLength();
        let collector = self.output.collector.as_ref();
        if !collector.expect("setup").small_matrices
            || !(1..=4096).contains(&bases)
            || r.checkReadName().is_err()
            || !self.input.push(&r)
        {
            self.drain()?;
            return self.output.acceptRead(&r, reference);
        }
        self.bases += bases as usize;
        if self.input.len() >= if cfg!(test) { 7 } else { 128 } || self.bases >= 8192 {
            self.submit()?
        }
        Ok(())
    }
    fn complete(&mut self) -> NativeResult<()> {
        if self.failed {
            return Ok(());
        }
        self.messages(true)?;
        self.held = None;
        Ok(())
    }
    fn finish(&mut self) -> NativeResult<()> {
        self.output.finish()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::helpers::bam_projection::tests::{Random, directory, to_bam};
    use std::fmt::Write;

    #[test]
    fn batches_give_the_metrics_and_the_error_of_a_single_collector() {
        let directory = directory("flow-yield");
        let path = |name: &str| directory.join(name).to_string_lossy().into_owned();
        let (input, output) = (path("reads.sam"), path("metrics.txt"));
        let mut random = Random(5);
        let mut failed = 0;
        for round in 0..60 {
            let mut text = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n".to_owned();
            text += "@RG\tID:a\tSM:s\tPL:ULTIMA\tFO:TGCA\tmc:12\n";
            text += "@RG\tID:b\tSM:s\tPL:ULTIMA\tFO:TGCATGCATGCA\tmc:8\n";
            text += "@RG\tID:c\tSM:s\tPL:ILLUMINA\n";
            let reads = random.below(300);
            // In some rounds one read or two have no flows.
            let bad =
                [round % 4 == 3, round % 8 == 7].map(|b| b.then(|| random.below(reads.max(1))));
            for i in 0..reads {
                let group = if bad.contains(&Some(i)) {
                    "c"
                } else {
                    ["a", "b"][random.below(2) as usize]
                };
                let flags = [0, 0, 0, 16, 256, 512, 2048][random.below(7) as usize];
                let (mut bases, mut errors) = (String::new(), String::new());
                for _ in 0..1 + random.below(40) {
                    let base = b"ACGT"[random.below(4) as usize] as char;
                    for _ in 0..1 + random.below(4) {
                        bases.push(base);
                        write!(errors, ",{}", random.below(3) as i32 - 1).unwrap();
                    }
                }
                let quality = "5".repeat(bases.len());
                writeln!(
                    text,
                    "r{i}\t{flags}\tchr1\t{}\t9\t{}M\t*\t0\t0\t{bases}\t{quality}\tRG:Z:{group}\ttp:B:c{errors}",
                    i + 1,
                    bases.len()
                )
                .unwrap();
            }
            std::fs::write(&input, text).unwrap();
            let bam = to_bam(std::path::Path::new(&input));
            let run = |input: &str, histogram: bool, batches: bool| {
                let scan = SinglePassSamProgram {
                    input,
                    io: Default::default(),
                    assume_sorted: true,
                    stop_after: 0,
                };
                let mut command = CollectQualityYieldMetricsFlow {
                    output: &output,
                    headers: MetricsFile::new(),
                    args: FlowBasedArgumentCollection::new(),
                    secondary: round % 2 == 0,
                    supplementary: round % 3 == 0,
                    histogram,
                    collector: None,
                };
                let result = if batches {
                    let mut jobs = FlowJobs {
                        output: &mut command,
                        input: PackedRecords::new(),
                        jobs: Ordered::new(),
                        held: None,
                        failed: false,
                        bases: 0,
                        batched: 0,
                    };
                    let result = scan.makeItSo(&mut jobs);
                    assert!(result.is_err() || jobs.batched == reads as usize);
                    result
                } else {
                    scan.doWork(&mut command)
                };
                result.map_err(|e| e.to_string())?;
                std::fs::read_to_string(&output).map_err(|e| e.to_string())
            };
            let expected = run(&input, false, false);
            failed += usize::from(expected.is_err());
            assert_eq!(run(&input, false, true), expected, "{round}");
            // The jobs of a BAM file, and the histogram in the order of the file
            for histogram in [false, true] {
                let expected = run(&input, histogram, false);
                assert_eq!(
                    run(bam.to_str().unwrap(), histogram, false),
                    expected,
                    "{round}"
                );
            }
        }
        std::fs::remove_dir_all(directory).unwrap();
        assert!((5..30).contains(&failed), "{failed}");
    }

    #[test]
    fn scores_that_are_kept_are_those_of_the_formula() {
        let mut random = Random(9);
        let mut kept = Scores([(0, 0); 1024]);
        let mut seen: Vec<f64> = (0..4000)
            .map(|_| f64::from(random.below(5000)) / 4990. - 1e-4)
            .collect();
        seen.extend([
            0.,
            -0.,
            1.,
            1. - 1e-16,
            1e-10,
            1e-11,
            f64::NAN,
            f64::INFINITY,
        ]);
        for _ in 0..3 {
            for &p in &seen {
                let score = round_f64(-10. * log10(p));
                let expected = if p == 0. {
                    (100, vec!["zero errorProb on".to_owned()])
                } else if (0..=100).contains(&score) {
                    (score as u8, vec![])
                } else {
                    let text = format!("qual {score} is out of range on");
                    (score.clamp(0, 100) as u8, vec![text])
                };
                let mut warnings = Vec::new();
                let found = kept.of(p, |text| {
                    warnings.push(text);
                    Ok(())
                });
                assert_eq!((found.unwrap(), warnings), expected, "{p}");
            }
        }
    }
}
