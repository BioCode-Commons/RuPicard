//! Single-pass quality yield, alternative nucleotide scores and per-cycle means.
use super::single_pass_sam_program::{SinglePassCollector, SinglePassSamProgram};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::samtools::{
    SAMAttributeKey, SAMFileHeader, SAMRecord, SAMUtils,
    metrics::{MetricBase, MetricField, MetricsFile},
    reference::ReferenceSequence,
    util::Histogram,
};
use rupicard_jdk::java::lang::throwable::JavaException;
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
    fn add_read_totals(&mut self, counts: [i64; 4], pf: bool) {
        for (dest, delta) in self.counts.iter_mut().zip(counts) {
            dest[0] = dest[0].wrapping_add(delta);
            if pf {
                dest[1] = dest[1].wrapping_add(delta);
            }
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

// SNVQ emits the mean for each cycle. Preserve SeriesStats' addition order
// and Java int wraparound without maintaining an unused tree per cycle.
#[derive(Default)]
struct CycleMean {
    sum: f64,
    count: i32,
}
impl CycleMean {
    fn add(&mut self, q: i32) {
        self.sum += f64::from(q);
        self.count = self.count.wrapping_add(1);
    }
    fn mean(&self) -> f64 {
        if self.count == 0 {
            f64::NAN
        } else {
            self.sum / f64::from(self.count)
        }
    }
}

struct Distribution {
    label: &'static str,
    counts: Box<[f64; 256]>,
    cycles: Vec<CycleMean>,
}
impl Distribution {
    fn new(label: &'static str) -> Self {
        Self {
            label,
            counts: Box::new([0.0; 256]),
            cycles: Vec::new(),
        }
    }
    fn add(&mut self, position: usize, q: i32) {
        // The input is a signed quality byte or a validated Phred value.
        self.counts[(q - i32::from(i8::MIN)) as usize] += 1.0;
        if position == self.cycles.len() {
            self.cycles.push(CycleMean::default());
        }
        self.cycles[position].add(q);
    }
    fn bins(&self) -> Histogram<i32> {
        let mut h = Histogram::withLabels("KEY", self.label);
        for (q, &n) in (i8::MIN..=i8::MAX).zip(self.counts.iter()) {
            if n != 0.0 {
                h.incrementBy(i32::from(q), n);
            }
        }
        h
    }
    fn means(&self, label: &str) -> Histogram<i32> {
        let mut h = Histogram::withLabels("KEY", label);
        for (i, s) in self.cycles.iter().enumerate() {
            h.incrementBy(i as i32, s.mean());
        }
        h
    }
}
fn tag(rec: &SAMRecord, key: impl SAMAttributeKey) -> NativeResult<&[u8]> {
    rec.getStringAttribute(key)?
        .map(str::as_bytes)
        .ok_or_else(|| {
            JavaException {
                class: "java.lang.NullPointerException",
                message: Some(
                    concat!(
                        "Cannot invoke \"String.getBytes()\" because the return value of ",
                        "\"htsjdk.samtools.SAMRecord.getStringAttribute(String)\" is null"
                    )
                    .into(),
                ),
            }
            .into()
        })
}

// With histograms off, only totals and three thresholds are observed.
// Accumulate locally so malformed tags still reach the original position-major
// path without a partial update. A short tag may be legal at skipped bases.
fn summary_counts(bases: &[u8], quals: &[u8], tags: [&[u8]; 4]) -> Option<([i64; 4], [i64; 4])> {
    let mut snv = [0i64; 4];
    for (letter, tag) in b"ACGT".iter().zip(tags) {
        let used = tag.get(..bases.len())?;
        // Widen the counts after at most 128 groups of 16. Each lane
        // receives at most one count per group, so it fits in one byte.
        // Invalid included scores still select the position-major fallback.
        for (block, scores) in bases.chunks(128 * 16).zip(used.chunks(128 * 16)) {
            let (chunks, tail) = block.as_chunks::<16>();
            let (score_chunks, score_tail) = scores.as_chunks::<16>();
            let mut lanes = [[0u8; 16]; 4];
            let mut bad = [0u8; 16];
            for (b, q) in chunks.iter().zip(score_chunks) {
                for i in 0..16 {
                    let keep = b[i] != *letter;
                    bad[i] |= u8::from(keep & !(33..=126).contains(&q[i]));
                    lanes[0][i] += u8::from(keep);
                    lanes[1][i] += u8::from(keep & (q[i] >= 53));
                    lanes[2][i] += u8::from(keep & (q[i] >= 63));
                    lanes[3][i] += u8::from(keep & (q[i] >= 73));
                }
            }
            if bad != [0; 16] {
                return None;
            }
            for (count, lane) in snv.iter_mut().zip(lanes) {
                *count =
                    count.wrapping_add(i64::from(lane.into_iter().map(u16::from).sum::<u16>()));
            }
            for (&base, &q) in tail.iter().zip(score_tail) {
                if base == *letter {
                    continue;
                }
                if !(33..=126).contains(&q) {
                    return None;
                }
                snv[0] = snv[0].wrapping_add(1);
                snv[1] = snv[1].wrapping_add(i64::from(q >= 53));
                snv[2] = snv[2].wrapping_add(i64::from(q >= 63));
                snv[3] = snv[3].wrapping_add(i64::from(q >= 73));
            }
        }
    }
    // The caller already added getReadLength() to the base total.
    let mut base_counts = [0i64; 4];
    for &byte in quals {
        let q = byte as i8;
        base_counts[1] += i64::from(q >= 20);
        base_counts[2] += i64::from(q >= 30);
        base_counts[3] += i64::from(q >= 40);
    }
    Some((base_counts, snv))
}

// summary_counts has already checked every included quality. Each cycle
// receives its scores in A, C, G, T order, even when cycles interleave.
fn add_distributions(
    [base, snv]: &mut [Distribution; 2],
    bases: &[u8],
    quals: &[u8],
    tags: [&[u8]; 4],
) {
    for hist in [&mut *base, &mut *snv] {
        if hist.cycles.len() < bases.len() {
            hist.cycles.resize_with(bases.len(), CycleMean::default);
        }
    }
    for (&byte, cycle) in quals.iter().zip(&mut base.cycles) {
        let q = byte as i8;
        base.counts[usize::from(byte ^ 128)] += 1.0;
        cycle.add(i32::from(q));
    }
    for (&letter, scores) in b"ACGT".iter().zip(tags) {
        for ((&call, &byte), cycle) in bases.iter().zip(scores).zip(&mut snv.cycles) {
            if call != letter {
                let q = byte - 33;
                snv.counts[usize::from(q) + 128] += 1.0;
                cycle.add(i32::from(q));
            }
        }
    }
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
        self.observe(rec, None)
    }
    fn observe(&mut self, rec: &SAMRecord, scratch: Option<&mut [u8]>) -> NativeResult<()> {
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
        // Only the private final pass can consume packed fields without
        // populating record caches. Preserve the getter order on fallback.
        let disposable = scratch.is_some();
        let keys = [*b"qa", *b"qc", *b"qg", *b"qt"].map(i16::from_le_bytes);
        // When every required field is a unique printable BAM string,
        // one checked scan also supplies the alternate quality tag. This
        // includes an alternate key equal to one of the four SNV keys.
        let projected = if disposable
            && let Some(key) = m.alternate.as_deref()
            && let [a, b] = key.as_bytes()
            && a.is_ascii_alphabetic()
            && b.is_ascii_alphanumeric()
        {
            rec.pending_bam_ascii_tags([
                keys[0],
                keys[1],
                keys[2],
                keys[3],
                i16::from_le_bytes([*a, *b]),
            ])
        } else {
            None
        };
        let packed = scratch
            .filter(|_| m.alternate.is_none())
            .and_then(|buf| rec.pending_bam_bases_and_qualities(buf));
        let (bases, quals) = if let Some(fields) = packed {
            fields
        } else {
            let quals = if let Some(key) = &m.alternate {
                let alt = &mut self.alternate_scores;
                alt.clear();
                alt.extend_from_slice(match projected {
                    Some(fields) => fields[4],
                    None => tag(rec, key.as_str())?,
                });
                SAMUtils::fastqToPhredInPlace(alt)?;
                &alt[..]
            } else {
                rec.getBaseQualities().unwrap_or_default()
            };
            let bases = rec.getReadBases().unwrap_or_default();
            (bases, quals)
        };
        if quals.len() != bases.len() {
            return Err("quality string length does not match bases string".into());
        }
        // Only the private single-collector loop discards the record
        // immediately. Public and shared callers must populate the normal
        // attribute cache, which can affect subsequent shallow clones.
        let tags = if let Some([qa, qc, qg, qt, _]) = projected {
            [qa, qc, qg, qt]
        } else if disposable
            && m.alternate.is_none()
            && let Some(tags) = rec.pending_bam_ascii_tags(keys)
        {
            tags
        } else {
            [
                tag(rec, keys[0])?,
                tag(rec, keys[1])?,
                tag(rec, keys[2])?,
                tag(rec, keys[3])?,
            ]
        };
        if let Some((base_counts, snv_counts)) = summary_counts(bases, quals, tags) {
            if let Some(hist) = &mut self.hist {
                add_distributions(hist, bases, quals, tags);
            }
            m.base.add_read_totals(base_counts, pf);
            m.snv.add_read_totals(snv_counts, pf);
            return Ok(());
        }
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
impl CollectQualityYieldMetricsSNVQ<'_> {
    /// Run this collector alone on a private input stream.
    pub fn run_single_pass(&mut self, scan: &SinglePassSamProgram<'_>) -> NativeResult<()> {
        struct Single<'a, 'b>(&'a mut CollectQualityYieldMetricsSNVQ<'b>, [u8; 512]);
        #[allow(non_snake_case)]
        impl SinglePassCollector for Single<'_, '_> {
            fn usesNoRefReads(&self) -> bool {
                self.0.usesNoRefReads()
            }
            fn setup(&mut self, header: &SAMFileHeader, input: &str) -> NativeResult<()> {
                self.0.setup(header, input)
            }
            fn acceptRead(
                &mut self,
                record: &SAMRecord,
                _: Option<&ReferenceSequence>,
            ) -> NativeResult<()> {
                self.0
                    .collector
                    .as_mut()
                    .ok_or("Collector not initialized")?
                    .observe(record, Some(&mut self.1))
            }
            fn finish(&mut self) -> NativeResult<()> {
                self.0.finish()
            }
        }
        scan.run_disposable(&mut Single(self, [0; 512]))
    }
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
            self.headers.addHistogram(b.bins());
            self.headers.addHistogram(s.bins());
            c.addHistograms(&mut self.headers);
        }
        Ok(self.headers.writeFile(self.output)?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::picard::util::series_stats::SeriesStats;

    #[test]
    fn signed_bins_and_cycle_means_match_series_stats() {
        let mut d = Distribution::new("BQ_COUNT");
        assert!(d.bins().isEmpty());
        assert!(d.means("cycle").isEmpty());
        let mut expected = Histogram::withLabels("KEY", "BQ_COUNT");
        let mut series: Vec<_> = (0..31).map(|_| SeriesStats::new()).collect();
        for (n, q) in (i8::MIN..=i8::MAX).cycle().take(1001).enumerate() {
            for (position, s) in series.iter_mut().take(1 + n % 31).enumerate() {
                let q = i32::from(q);
                d.add(position, q);
                s.add(f64::from(q));
                expected.incrementBy(q, 1.0);
            }
        }
        let actual = d.bins();
        assert_eq!(actual.getValueLabel(), expected.getValueLabel());
        assert!(actual.keySet().eq(expected.keySet()));
        for key in actual.keySet() {
            assert_eq!(
                actual.get(key).unwrap().getValue(),
                expected.get(key).unwrap().getValue()
            );
        }
        let means = d.means("cycle");
        assert_eq!(means.size(), 31);
        for (i, s) in series.iter().enumerate() {
            assert_eq!(
                means.get(&(i as i32)).unwrap().getValue().to_bits(),
                s.getMean().to_bits()
            );
        }
        let mut cycle = CycleMean {
            sum: 7.0,
            count: i32::MAX,
        };
        cycle.add(-1);
        assert_eq!(cycle.mean(), 6.0 / f64::from(i32::MIN));
        cycle.count = -1;
        cycle.add(1);
        assert!(cycle.mean().is_nan());
        let mut sparse = Distribution::new("SNVQ_COUNT");
        sparse.add(0, 0);
        sparse.add(0, 93);
        assert!(sparse.bins().keySet().copied().eq([0, 93]));
    }

    #[test]
    fn distributions_keep_cycle_order_and_skip_excluded_bytes() {
        let new = || [Distribution::new("base"), Distribution::new("snv")];
        let mut old = new();
        let mut fast = new();
        for hist in [&mut old, &mut fast] {
            for d in hist {
                d.cycles.push(super::CycleMean {
                    count: i32::MAX,
                    sum: 9007199254740992.0,
                });
            }
        }
        for n in [0, 1, 3, 16, 15, 17, 255, 257, 33, 2049, 9] {
            let bases = b"ACGTNacgtn"
                .iter()
                .copied()
                .cycle()
                .take(n)
                .collect::<Vec<_>>();
            let quals = (0..=255).cycle().take(n).collect::<Vec<u8>>();
            let tags: [Vec<u8>; 4] = std::array::from_fn(|j| {
                bases
                    .iter()
                    .enumerate()
                    .map(|(i, &b)| {
                        if b == b"ACGT"[j] {
                            255
                        } else {
                            33 + ((i + 23 * j) % 94) as u8
                        }
                    })
                    .collect()
            });
            let values = tags.each_ref().map(Vec::as_slice);
            assert!(super::summary_counts(&bases, &quals, values).is_some());
            super::add_distributions(&mut fast, &bases, &quals, values);
            for (i, &q) in quals.iter().enumerate() {
                for (&base, tag) in b"ACGT".iter().zip(values) {
                    if bases[i] != base {
                        old[1].add(i, i32::from(tag[i]) - 33);
                    }
                }
                old[0].add(i, i32::from(q as i8));
            }
            for (a, b) in old.iter().zip(&fast) {
                assert_eq!(a.counts, b.counts);
                assert_eq!(a.cycles.len(), b.cycles.len());
                for (x, y) in a.cycles.iter().zip(&b.cycles) {
                    assert_eq!(x.sum.to_bits(), y.sum.to_bits());
                    assert_eq!(x.count, y.count);
                }
            }
        }
    }

    #[test]
    fn summary_matches_signed_quality_and_tag_exclusions() {
        let quals: Vec<_> = (0..=255u8).collect();
        let tags: [Vec<u8>; 4] =
            std::array::from_fn(|i| (0..256).map(|n| 33 + ((n + 17 * i) % 94) as u8).collect());
        for len in [
            0, 1, 3, 7, 8, 15, 16, 17, 31, 32, 33, 63, 64, 65, 99, 128, 255, 256,
        ] {
            let bases: Vec<u8> = b"ACGTNacgt".iter().copied().cycle().take(len).collect();
            let (b, s) =
                summary_counts(&bases, &quals[..len], tags.each_ref().map(Vec::as_slice)).unwrap();
            for pf in [false, true] {
                let (mut want_b, mut want_s) = (Scores::default(), Scores::default());
                let (mut got_b, mut got_s) = (Scores::default(), Scores::default());
                for (pos, &base) in bases.iter().enumerate() {
                    want_b.add(i32::from(quals[pos] as i8), pf);
                    for (letter, tag) in b"ACGT".iter().zip(&tags) {
                        if base != *letter {
                            want_s.total(1, pf);
                            want_s.add(
                                SAMUtils::fastqToPhredChar(char::from(tag[pos])).unwrap(),
                                pf,
                            );
                        }
                    }
                }
                got_b.add_read_totals(b, pf);
                got_s.add_read_totals(s, pf);
                assert_eq!(got_b.counts, want_b.counts);
                assert_eq!(got_s.counts, want_s.counts);
            }
        }
        for v in 0u8..=255 {
            let a = [v];
            let tags: [&[u8]; 4] = [&a, b"!", b"!", b"!"];
            assert!(summary_counts(b"A", b"!", tags).is_some());
            assert_eq!(
                summary_counts(b"C", b"!", tags).is_some(),
                (33..=126).contains(&v)
            );
        }
        assert!(summary_counts(b"A", b"!", [b"", b"!", b"!", b"!"]).is_none());
    }

    #[test]
    fn blocked_summary_preserves_short_tails_and_errors() {
        fn scalar(bases: &[u8], quals: &[u8], tags: [&[u8]; 4]) -> Option<([i64; 4], [i64; 4])> {
            let mut snv = [0i64; 4];
            for (letter, tag) in b"ACGT".iter().zip(tags) {
                let used = tag.get(..bases.len())?;
                let mut malformed = false;
                for (&base, &q) in bases.iter().zip(used) {
                    let include = base != *letter;
                    malformed |= include & !(33..=126).contains(&q);
                    snv[0] = snv[0].wrapping_add(i64::from(include));
                    snv[1] = snv[1].wrapping_add(i64::from(include & (q >= 53)));
                    snv[2] = snv[2].wrapping_add(i64::from(include & (q >= 63)));
                    snv[3] = snv[3].wrapping_add(i64::from(include & (q >= 73)));
                }
                if malformed {
                    return None;
                }
            }
            // The caller already added getReadLength() to the base total.
            let mut base_counts = [0i64; 4];
            for &byte in quals {
                let q = byte as i8;
                base_counts[1] += i64::from(q >= 20);
                base_counts[2] += i64::from(q >= 30);
                base_counts[3] += i64::from(q >= 40);
            }
            Some((base_counts, snv))
        }

        for n in [
            0usize, 1, 15, 16, 17, 31, 32, 33, 149, 150, 151, 255, 256, 2047, 2048, 2049, 4095,
            4096, 8193,
        ] {
            let bases = b"ACGTNacgt"
                .iter()
                .copied()
                .cycle()
                .take(n)
                .collect::<Vec<_>>();
            let quals = (0..=255).cycle().take(n).collect::<Vec<u8>>();
            let mut tag = (33..=126).cycle().take(n).collect::<Vec<u8>>();
            let compare = |t: &[u8]| {
                let tags = [t; 4];
                assert_eq!(
                    summary_counts(&bases, &quals, tags),
                    scalar(&bases, &quals, tags)
                );
            };
            compare(&tag);
            if n != 0 {
                compare(&tag[..n - 1]);
            }
            for at in [0, 15, 16, 127, 255, 2047, 2048, n.saturating_sub(1)] {
                if at >= n {
                    continue;
                }
                let saved = tag[at];
                for v in [0, 1, 32, 33, 52, 53, 62, 63, 72, 73, 126, 127, 128, 255] {
                    tag[at] = v;
                    compare(&tag);
                }
                tag[at] = saved;
            }
            let full = vec![126; n];
            let none = vec![b'N'; n];
            let (_, counts) = summary_counts(&none, &quals, [&full; 4]).unwrap();
            assert_eq!(counts, [4 * n as i64; 4]);
        }
    }
}
