//! Native flow yield and cycle histograms from CollectQualityYieldMetricsFlow.java.
use super::single_pass_sam_program::SinglePassCollector;
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    flow::{
        flow_based_argument_collection::FlowBasedArgumentCollection,
        flow_based_key_codec::FlowBasedKeyCodec, flow_based_read::FlowBasedRead,
    },
    util::series_stats::SeriesStats,
};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMRecord,
    metrics::{MetricBase, MetricField, MetricsFile},
    reference::ReferenceSequence,
    util::{Histogram, IOUtil},
};
use rupicard_jdk::java::lang::math::round_f64;
const BEAN: &str = "picard.analysis.CollectQualityYieldMetricsFlow$QualityYieldMetricsFlow";
const CYCLE_LENGTH: usize = 4;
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
        let other = other
            .downcast_ref::<Self>()
            .ok_or("Only objects of the same type can be merged")?;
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
    bins: Histogram<i32>,
    cycles: Vec<SeriesStats>,
}
pub struct QualityYieldMetricsCollectorFlow {
    secondary: bool,
    supplementary: bool,
    args: FlowBasedArgumentCollection,
    metrics: QualityYieldMetricsFlow,
    hist: Option<FlowHistogram>,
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
            rec.getHeader()
                .ok_or("NullPointerException: record header is null")?,
            rec,
        )?;
        if !info.is_flow_platform {
            return Err("Reads should originate from a flow based platform".into());
        }
        let read = FlowBasedRead::new(rec, info.flow_order.as_deref(), info.max_class, self.args)?;
        m.pf_reads = m.pf_reads.wrapping_add(1);
        m.pf_flows = m.pf_flows.wrapping_add(i64::from(read.getNFlows()));
        let quals = Self::getFlowQualities(&read)?;
        for &q in &quals {
            m.pf_q20_equivalent_yield = m.pf_q20_equivalent_yield.wrapping_add(i64::from(q));
            m.pf_q20_flows = m.pf_q20_flows.wrapping_add(i64::from(q >= 20));
            m.pf_q30_flows = m.pf_q30_flows.wrapping_add(i64::from(q >= 30));
        }
        if let Some(hist) = &mut self.hist {
            let count = ((quals.len() as f32 / CYCLE_LENGTH as f32).ceil()) as usize;
            if count < quals.len().div_ceil(CYCLE_LENGTH) {
                return Err("ArrayIndexOutOfBoundsException: cycle".into());
            }
            while hist.cycles.len() < count {
                hist.cycles.push(SeriesStats::new());
            }
            for cycle in 0..count {
                let start = (cycle * CYCLE_LENGTH).min(quals.len());
                let scores = &quals[start..(start + CYCLE_LENGTH).min(quals.len())];
                let mut sum = 0i32;
                for &q in scores {
                    hist.bins.incrementBy(i32::from(q), 1.0);
                    sum += i32::from(q);
                }
                let id = if rec.getReadNegativeStrandFlag() {
                    count - 1 - cycle
                } else {
                    cycle
                };
                hist.cycles[id].add(f64::from(sum) / scores.len() as f64);
            }
        }
        Ok(())
    }
    fn getFlowQualities(read: &FlowBasedRead<'_>) -> NativeResult<Vec<u8>> {
        Ok(Self::computeErrorProb(read)?
            .into_iter()
            .map(|p| {
                if p == 0. {
                    100
                } else {
                    round_f64(-10. * p.log10()).clamp(0, 100) as u8
                }
            })
            .collect())
    }
    fn computeErrorProb(read: &FlowBasedRead<'_>) -> NativeResult<Vec<f64>> {
        let mut result = Vec::with_capacity(read.getKey().len());
        for (i, &key) in read.getKey().iter().enumerate() {
            let mut sum = 0.;
            let mut called = 0.;
            let call = key.min(read.getMaxHmer());
            for j in 0..=read.getMaxHmer() {
                let p = read.getProb(i as i32, j)?;
                sum += p;
                if j == call {
                    called = p;
                }
            }
            result.push(1. - called / sum);
        }
        Ok(result)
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
#[allow(non_snake_case)]
impl SinglePassCollector for CollectQualityYieldMetricsFlow<'_> {
    fn usesNoRefReads(&self) -> bool {
        true
    }
    fn setup(&mut self, _header: &SAMFileHeader, _input: &str) -> NativeResult<()> {
        IOUtil::assertFileIsWritable(self.output)?;
        let mut c =
            QualityYieldMetricsCollectorFlow::new(self.secondary, self.supplementary, self.args);
        if self.histogram {
            c.hist = Some(FlowHistogram {
                bins: Histogram::withLabels("KEY", "QUAL_COUNT"),
                cycles: Vec::new(),
            });
        }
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
            self.headers.addHistogram(hist.bins.clone());
            c.addHistograms(&mut self.headers);
        }
        Ok(self.headers.writeFile(self.output)?)
    }
}
