//! Single-pass quality yield, alternative nucleotide scores and per-cycle means.
use super::single_pass_sam_program::SinglePassCollector;
use crate::picard::{
    cmdline::command_line_program::{NativeResult, check_files},
    util::series_stats::SeriesStats,
};
use ruhtsjdk::htsjdk::samtools::{
    SAMAttributeKey, SAMFileHeader, SAMRecord, SAMUtils,
    metrics::{MetricBase, MetricField, MetricsFile},
    reference::ReferenceSequence,
    util::Histogram,
};
const BEAN: &str = "picard.analysis.CollectQualityYieldMetricsSNVQ$QualityYieldMetrics";

#[derive(Default)]
struct Scores {
    // The first row counts all values. Rows 1..=3 count Q20, Q30 and Q40.
    counts: [[i64; 2]; 4],
    pct: [[f64; 3]; 2],
}
impl Scores {
    fn total(&mut self, amount: i64, pf: bool) {
        self.counts[0][0] = self.counts[0][0].wrapping_add(amount);
        if pf {
            self.counts[0][1] = self.counts[0][1].wrapping_add(amount);
        }
    }
    fn add(&mut self, q: i32, pf: bool) {
        let last = usize::from(q >= 20) + usize::from(q >= 30) + usize::from(q >= 40);
        for pair in &mut self.counts[1..1 + last] {
            pair[0] = pair[0].wrapping_add(1);
            pair[1] = pair[1].wrapping_add(i64::from(pf));
        }
    }
    fn derive(&mut self) {
        for (k, fields) in self.pct.iter_mut().enumerate() {
            let count = self.counts[0][k];
            for (pct, pair) in fields.iter_mut().zip(&self.counts[1..]) {
                *pct = if count == 0 {
                    0.0
                } else {
                    pair[k] as f64 / count as f64
                };
            }
        }
    }
    fn add_counts(&mut self, other: &Self) {
        for (x, y) in self
            .counts
            .iter_mut()
            .flatten()
            .zip(other.counts.iter().flatten())
        {
            *x = x.wrapping_add(*y);
        }
    }
    fn columns(&self, group: &str, row: &mut Vec<MetricField>) {
        for (prefix, pair) in ["", "Q20_", "Q30_", "Q40_"].into_iter().zip(self.counts) {
            let total = if prefix.is_empty() { "TOTAL_" } else { prefix };
            row.push(MetricField::new(format!("{total}{group}"), pair[0]));
            row.push(MetricField::new(format!("PF_{prefix}{group}"), pair[1]));
        }
        for (prefix, col) in ["", "PF_"].into_iter().zip(self.pct) {
            for (cutoff, pct) in [20, 30, 40].into_iter().zip(col) {
                row.push(MetricField::new(
                    format!("PCT_{prefix}Q{cutoff}_{group}"),
                    pct,
                ));
            }
        }
    }
}
#[derive(Default)]
pub struct QualityYieldMetrics {
    reads: [i64; 2],
    read_length: i32,
    base: Scores,
    snv: Scores,
    alternate: Option<String>,
}
#[allow(non_snake_case)]
impl QualityYieldMetrics {
    pub fn new() -> Self {
        Self::withAlternateQualityAttribute(None)
    }
    pub fn withAlternateQualityAttribute(alternate: Option<String>) -> Self {
        Self {
            alternate,
            ..Self::default()
        }
    }
    pub fn calculateDerivedFields(&mut self) {
        self.read_length = if self.reads[0] == 0 {
            0
        } else {
            self.base.counts[0][0].wrapping_div(self.reads[0]) as i32
        };
        self.base.derive();
        self.snv.derive();
    }
    pub fn merge(&mut self, other: &dyn std::any::Any) -> NativeResult<&mut Self> {
        let other = other
            .downcast_ref::<Self>()
            .ok_or("Only objects of the same type can be merged")?;
        for (v, n) in self.reads.iter_mut().zip(other.reads) {
            *v = v.wrapping_add(n);
        }
        self.base.add_counts(&other.base);
        self.snv.add_counts(&other.snv);
        // Picard checks the final, non-additive field after the numeric fields.
        match (&self.alternate, &other.alternate) {
            (None, _) => self.alternate = other.alternate.clone(),
            (Some(a), Some(b)) if a != b => {
                return Err("Field alternateQualityAttribute has different values".into());
            }
            _ => {}
        }
        self.calculateDerivedFields();
        Ok(self)
    }
    fn row(&self) -> MetricBase {
        let mut row = vec![
            MetricField::new("TOTAL_READS", self.reads[0]),
            MetricField::new("PF_READS", self.reads[1]),
            MetricField::new("READ_LENGTH", self.read_length),
        ];
        self.base.columns("BASES", &mut row);
        self.snv.columns("SNVQ", &mut row);
        MetricBase::withFields(BEAN, row)
    }
}

struct Distribution {
    bins: Histogram<i32>,
    cycles: Vec<SeriesStats>,
}
impl Distribution {
    fn new(label: &str) -> Self {
        Self {
            bins: Histogram::withLabels("KEY", label),
            cycles: Vec::new(),
        }
    }
    fn add(&mut self, position: usize, q: i32) {
        self.bins.incrementBy(q, 1.0);
        if position == self.cycles.len() {
            self.cycles.push(SeriesStats::new());
        }
        self.cycles[position].add(f64::from(q));
    }
    fn means(&self, label: &str) -> Histogram<i32> {
        let mut h = Histogram::withLabels("KEY", label);
        for (i, s) in self.cycles.iter().enumerate() {
            h.incrementBy(i as i32, s.getMean());
        }
        h
    }
}
fn tag(rec: &SAMRecord, key: impl SAMAttributeKey) -> NativeResult<&[u8]> {
    rec.getStringAttribute(key)?
        .map(str::as_bytes)
        .ok_or_else(|| "Missing quality string attribute".into())
}

pub struct QualityYieldMetricsCollector {
    secondary: bool,
    supplementary: bool,
    metrics: QualityYieldMetrics,
    alternate_scores: Vec<u8>,
    hist: Option<[Distribution; 2]>,
}
#[allow(non_snake_case)]
impl QualityYieldMetricsCollector {
    pub fn new(alternate: Option<String>, secondary: bool, supplementary: bool) -> Self {
        Self {
            secondary,
            supplementary,
            metrics: QualityYieldMetrics::withAlternateQualityAttribute(alternate),
            alternate_scores: Vec::new(),
            hist: None,
        }
    }
    pub fn acceptRecord(
        &mut self,
        rec: &SAMRecord,
        _reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        if (!self.secondary && rec.isSecondaryAlignment())
            || (!self.supplementary && rec.getSupplementaryAlignmentFlag())
        {
            return Ok(());
        }
        let pf = !rec.getReadFailsVendorQualityCheckFlag();
        let m = &mut self.metrics;
        m.reads[0] = m.reads[0].wrapping_add(1);
        m.reads[1] = m.reads[1].wrapping_add(i64::from(pf));
        m.base.total(i64::from(rec.getReadLength()), pf);
        let quals = if let Some(key) = &m.alternate {
            let alt = &mut self.alternate_scores;
            alt.clear();
            alt.extend_from_slice(tag(rec, key.as_str())?);
            SAMUtils::fastqToPhredInPlace(alt)?;
            &alt[..]
        } else {
            rec.getBaseQualities().unwrap_or_default()
        };
        let bases = rec.getReadBases().unwrap_or_default();
        if quals.len() != bases.len() {
            return Err("quality string length does not match bases string".into());
        }
        let tags = [
            tag(rec, i16::from_le_bytes(*b"qa"))?,
            tag(rec, i16::from_le_bytes(*b"qc"))?,
            tag(rec, i16::from_le_bytes(*b"qg"))?,
            tag(rec, i16::from_le_bytes(*b"qt"))?,
        ];
        for (position, &byte) in quals.iter().enumerate() {
            let qual = i32::from(byte as i8);
            m.base.add(qual, pf);
            for (&base, values) in b"ACGT".iter().zip(tags) {
                if bases[position] == base {
                    continue;
                }
                let &v = values
                    .get(position)
                    .ok_or("SNV quality string is shorter than the read")?;
                let symbol = char::from_u32(u32::from(v as i8 as u16))
                    .expect("a sign-extended byte is never a surrogate");
                let q = SAMUtils::fastqToPhredChar(symbol)?;
                m.snv.total(1, pf);
                m.snv.add(q, pf);
                if let Some(hist) = &mut self.hist {
                    hist[1].add(position, q);
                }
            }
            if let Some(hist) = &mut self.hist {
                hist[0].add(position, qual);
            }
        }
        Ok(())
    }
    pub fn finish(&mut self) {
        self.metrics.calculateDerivedFields();
    }
    pub fn addMetricsToFile(&self, file: &mut MetricsFile<i32>) {
        file.addMetric(self.metrics.row());
    }
    pub fn addHistograms(&self, file: &mut MetricsFile<i32>) {
        if let Some([b, s]) = &self.hist {
            file.addHistogram(b.means("READ_INDEX_MEAN_BQ"));
            file.addHistogram(s.means("READ_INDEX_MEAN_SNVQ"));
        }
    }
}

pub struct CollectQualityYieldMetricsSNVQ<'a> {
    pub output: &'a str,
    pub headers: MetricsFile<i32>,
    pub alternate: Option<String>,
    pub secondary: bool,
    pub supplementary: bool,
    pub histogram: bool,
    pub collector: Option<QualityYieldMetricsCollector>,
}
#[allow(non_snake_case)]
impl SinglePassCollector for CollectQualityYieldMetricsSNVQ<'_> {
    fn usesNoRefReads(&self) -> bool {
        true
    }
    fn setup(&mut self, _header: &SAMFileHeader, input: &str) -> NativeResult<()> {
        check_files(&[input], Some(self.output))?;
        let mut c = QualityYieldMetricsCollector::new(
            self.alternate.clone(),
            self.secondary,
            self.supplementary,
        );
        if self.histogram {
            c.hist = Some([
                Distribution::new("BQ_COUNT"),
                Distribution::new("SNVQ_COUNT"),
            ]);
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
        if let Some([b, s]) = &c.hist {
            self.headers.addHistogram(b.bins.clone());
            self.headers.addHistogram(s.bins.clone());
            c.addHistograms(&mut self.headers);
        }
        Ok(self.headers.writeFile(self.output)?)
    }
}
