//! Single-pass quality yield, alternative nucleotide scores and per-cycle means.
use super::single_pass_sam_program::{BatchProgram, Counts, Plan, SinglePassCollector, Totals};
use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::{NativeResult, check_files_read_before};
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
    fn add(&mut self, counts: [i64; 4], pf: bool) {
        for (pair, count) in self.counts.iter_mut().zip(counts) {
            pair[0] = pair[0].wrapping_add(count);
            pair[1] = pair[1].wrapping_add(if pf { count } else { 0 });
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
        let other = other.downcast_ref::<Self>().ok_or_else(|| {
            exceptions::error(
                "picard.PicardException",
                "Only objects of the same type can be merged",
            )
        })?;
        self.add_counts(other);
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
    fn add_counts(&mut self, other: &Self) {
        for (v, n) in self.reads.iter_mut().zip(other.reads) {
            *v = v.wrapping_add(n);
        }
        self.base.add_counts(&other.base);
        self.snv.add_counts(&other.snv);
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

// A score is kept as a byte with this offset. The tags give none below 0, so there the byte 0 marks
// a base that does not count.
const OFFSET: u8 = 128;

/// The number of scores that count, and of those from 20, 30 and 40 on.
fn count(scores: &[u8]) -> [i64; 4] {
    let mut counts = [0; 4];
    for part in scores.chunks(255) {
        let mut bytes = [0u8; 4];
        for &score in part {
            for (n, least) in bytes
                .iter_mut()
                .zip([1, 20 + OFFSET, 30 + OFFSET, 40 + OFFSET])
            {
                *n += u8::from(score >= least);
            }
        }
        for (count, n) in counts.iter_mut().zip(bytes) {
            *count += i64::from(n);
        }
    }
    counts
}

/// The numbers of the scores, and the sum and the number of those at each position of the reads.
struct Distribution {
    // Four tables in turn, because equal scores follow each other and each count waits for the last one.
    scores: Box<[[i64; 256]; 4]>,
    sums: Vec<i64>,
    counts: Vec<i64>,
}
impl Distribution {
    fn new() -> Self {
        Self {
            scores: Box::new([[0; 256]; 4]),
            sums: Vec::new(),
            counts: Vec::new(),
        }
    }
    fn reserve(&mut self, length: usize) {
        if self.sums.len() < length {
            self.sums.resize(length, 0);
            self.counts.resize(length, 0);
        }
    }
    fn add(&mut self, scores: &[u8], counts: impl Fn(u8) -> bool) {
        let (parts, rest) = scores.as_chunks::<4>();
        let [t0, t1, t2, t3] = &mut *self.scores;
        for &[a, b, c, d] in parts {
            t0[usize::from(a)] += 1;
            t1[usize::from(b)] += 1;
            t2[usize::from(c)] += 1;
            t3[usize::from(d)] += 1;
        }
        for &score in rest {
            t0[usize::from(score)] += 1;
        }
        let places = self.sums.iter_mut().zip(&mut self.counts);
        for ((sum, n), &score) in places.zip(scores) {
            let counts = i32::from(counts(score));
            *sum += i64::from((i32::from(score) - i32::from(OFFSET)) & -counts);
            *n += i64::from(counts);
        }
    }
    fn merge(&mut self, other: &Self) {
        self.reserve(other.sums.len());
        for (to, from) in [
            (self.scores.as_flattened_mut(), other.scores.as_flattened()),
            (&mut self.sums, &other.sums),
            (&mut self.counts, &other.counts),
        ] {
            to.iter_mut().zip(from).for_each(|(n, m)| *n += m);
        }
    }
    fn bins(&self, label: &str) -> Histogram<i32> {
        let mut h = Histogram::withLabels("KEY", label);
        for i in 0..=u8::MAX {
            let n: i64 = self.scores.iter().map(|table| table[usize::from(i)]).sum();
            let score = i32::from(i) - i32::from(OFFSET);
            if n != 0 {
                h.incrementBy(score, n as f64);
            }
        }
        h
    }
    fn means(&self, label: &str) -> Histogram<i32> {
        let mut h = Histogram::withLabels("KEY", label);
        for (i, (&sum, &n)) in self.sums.iter().zip(&self.counts).enumerate() {
            // SeriesStats counts in an int.
            let mean = match n as i32 {
                0 => f64::NAN,
                n => sum as f64 / f64::from(n),
            };
            h.incrementBy(i as i32, mean);
        }
        h
    }
}
/// The first failure that Picard meets, position by position.
fn check(bases: &[u8], letters: [u8; 4], tags: [&[u8]; 4]) -> NativeResult<()> {
    for (position, &base) in bases.iter().enumerate() {
        for (letter, values) in letters.into_iter().zip(tags) {
            if letter == base {
                continue;
            }
            let &v = values
                .get(position)
                .ok_or_else(|| exceptions::bounds(position as i32, values.len()))?;
            let symbol = char::from_u32(u32::from(v as i8 as u16))
                .expect("a sign-extended byte is never a surrogate");
            SAMUtils::fastqToPhredChar(symbol)?;
        }
    }
    Ok(())
}
fn tag(rec: &SAMRecord, key: impl SAMAttributeKey) -> NativeResult<&[u8]> {
    rec.getStringAttribute(key)?
        .map(str::as_bytes)
        .ok_or_else(|| {
            let call = "htsjdk.samtools.SAMRecord.getStringAttribute(String)";
            exceptions::null(format!(
                r#"Cannot invoke "String.getBytes()" because the return value of "{call}" is null"#
            ))
            .into()
        })
}

pub struct QualityYieldMetricsCollector {
    secondary: bool,
    supplementary: bool,
    metrics: QualityYieldMetrics,
    alternate_scores: Vec<u8>,
    bases: Vec<u8>,
    scores: Vec<u8>,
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
            bases: Vec::new(),
            scores: Vec::new(),
            hist: None,
        }
    }
    fn with_histograms(mut self, histograms: bool) -> Self {
        self.hist = histograms.then(|| [Distribution::new(), Distribution::new()]);
        self
    }
    // Equivalence: EQP-SNVQ-COUNTS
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
        m.base.add([i64::from(rec.getReadLength()), 0, 0, 0], pf);
        let packed = match m.alternate {
            Some(_) => None,
            None => rec.packed_bases_and_qualities(),
        };
        let (letters, bases, quals) = if let Some((packed, quals)) = packed {
            self.bases.resize(2 * packed.len(), 0);
            let (pairs, _) = self.bases.as_chunks_mut();
            for (pair, byte) in pairs.iter_mut().zip(packed) {
                *pair = [byte >> 4, byte & 15];
            }
            // The codes of A, C, G and T in a BAM file.
            ([1, 2, 4, 8], &self.bases[..quals.len()], quals)
        } else {
            let quals = if let Some(key) = &m.alternate {
                let alt = &mut self.alternate_scores;
                alt.clear();
                alt.extend_from_slice(tag(rec, key.as_str())?);
                SAMUtils::fastqToPhredInPlace(alt)?;
                &alt[..]
            } else {
                rec.tryGetBaseQualities()?.unwrap_or_default()
            };
            (*b"ACGT", rec.tryGetReadBases()?.unwrap_or_default(), quals)
        };
        if quals.len() != bases.len() {
            return Err(exceptions::error(
                "picard.PicardException",
                "quality string length does not match bases string",
            )
            .into());
        }
        let keys = [*b"qa", *b"qc", *b"qg", *b"qt"].map(i16::from_le_bytes);
        let tags = if let Some(tags) = rec.pending_bam_ascii_tags(keys) {
            tags
        } else {
            let [a, c, g, t] = keys;
            [tag(rec, a)?, tag(rec, c)?, tag(rec, g)?, tag(rec, t)?]
        };
        let scores = &mut self.scores;
        scores.clear();
        scores.extend(quals.iter().map(|q| q ^ OFFSET));
        let [_, counts @ ..] = count(scores);
        m.base.add([0, counts[0], counts[1], counts[2]], pf);
        if let Some([base, snv]) = &mut self.hist {
            snv.reserve(bases.len());
            base.reserve(bases.len());
            base.add(scores, |_| true);
        }
        let mut valid = true;
        for (letter, values) in letters.into_iter().zip(tags) {
            // A tag can be too short if it is not needed there.
            valid &= bases.iter().skip(values.len()).all(|&base| base == letter);
            scores.resize(bases.len().min(values.len()), 0);
            let mut bad = 0;
            for ((score, &base), &v) in scores.iter_mut().zip(bases).zip(values) {
                let counts = u8::from(base != letter).wrapping_neg();
                bad |= counts & u8::from(!(33..=126).contains(&v));
                *score = counts & v.wrapping_add(OFFSET - 33);
            }
            valid &= bad == 0;
            m.snv.add(count(scores), pf);
            if let Some([_, snv]) = &mut self.hist {
                snv.add(scores, |score| score != 0);
                snv.scores.iter_mut().for_each(|table| table[0] = 0);
            }
        }
        if valid {
            Ok(())
        } else {
            check(bases, letters, tags)
        }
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
    fn new_collector(&self) -> QualityYieldMetricsCollector {
        let alternate = self.alternate.clone();
        QualityYieldMetricsCollector::new(alternate, self.secondary, self.supplementary)
            .with_histograms(self.histogram)
    }
}
impl BatchProgram for CollectQualityYieldMetricsSNVQ<'_> {
    // Equivalence: EQP-METRIC-BATCHES
    fn plan(&mut self, _reference: Option<&std::sync::Arc<ReferenceSequence>>) -> Option<Plan> {
        let local = self.new_collector();
        Some(Plan::new(
            move || Ok(local),
            |c, r| c.acceptRecord(r, None),
            |c| Totals::Snv(Box::new(c)),
        ))
    }
    // Equivalence: EQP-METRIC-BATCHES
    fn merge(&mut self, counts: Counts) -> NativeResult<()> {
        let Totals::Snv(part) = counts.0 else {
            unreachable!("plan and owner agree")
        };
        let c = self.collector.as_mut().expect("set up");
        c.metrics.add_counts(&part.metrics);
        for (all, part) in c.hist.iter_mut().flatten().zip(part.hist.iter().flatten()) {
            all.merge(part);
        }
        Ok(())
    }
}
#[allow(non_snake_case)]
impl SinglePassCollector for CollectQualityYieldMetricsSNVQ<'_> {
    fn batch_program(&mut self) -> Option<&mut dyn BatchProgram> {
        Some(self)
    }
    fn usesNoRefReads(&self) -> bool {
        true
    }
    fn onlyReads(&self) -> bool {
        true
    }
    fn setup(&mut self, _header: &SAMFileHeader, input: &str) -> NativeResult<()> {
        check_files_read_before(&[input], self.output)?;
        self.collector = Some(self.new_collector());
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
            self.headers.addHistogram(b.bins("BQ_COUNT"));
            self.headers.addHistogram(s.bins("SNVQ_COUNT"));
            c.addHistograms(&mut self.headers);
        }
        Ok(self
            .headers
            .writeFile(self.output)
            .map_err(|e| exceptions::metrics_file(self.output, e))?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::helpers::bam_projection::tests::{Random, directory, to_bam};
    use crate::picard::analysis::single_pass_sam_program::SinglePassSamProgram;
    use crate::picard::util::series_stats::SeriesStats;
    use ruhtsjdk::htsjdk::samtools::SAMTagValue;

    fn read(flags: i32, bases: &[u8], quals: &[u8], tags: [&[u8]; 4]) -> SAMRecord {
        let mut record = SAMRecord::new(None);
        record.setFlags(flags);
        record.setReadBases(bases.to_vec());
        record.setBaseQualities(quals.to_vec());
        for (key, tag) in ["qa", "qc", "qg", "qt"].into_iter().zip(tags) {
            let text = tag.iter().copied().map(char::from).collect();
            record.setAttribute(key, SAMTagValue::String(text)).unwrap();
        }
        record
    }
    fn collector() -> QualityYieldMetricsCollector {
        QualityYieldMetricsCollector::new(None, false, false).with_histograms(true)
    }

    /// The loop of Picard over the positions of a read.
    #[test]
    fn histograms_and_cycle_means_match_series_stats() {
        let empty = collector().hist.unwrap();
        assert!(
            empty
                .iter()
                .all(|d| d.bins("").isEmpty() && d.means("").isEmpty())
        );
        let mut parts = [collector(), collector()];
        let names = [["BQ_COUNT", "BQ"], ["SNVQ_COUNT", "SNVQ"]];
        let mut bins = names.map(|[name, _]| Histogram::withLabels("KEY", name));
        let mut series: [Vec<SeriesStats>; 2] = Default::default();
        for n in 0..300 {
            let length = n * 7 % 263;
            let bases: Vec<_> = b"ACGTNacgt"
                .iter()
                .copied()
                .cycle()
                .skip(n)
                .take(length)
                .collect();
            let quals: Vec<_> = (0..length).map(|i| (i * 5 + n) as u8).collect();
            let tags: [Vec<u8>; 4] = std::array::from_fn(|t| {
                let value = |(i, &base)| match base == b"ACGT"[t] {
                    true => b' ',
                    false => 33 + ((i * 3 + n + 17 * t) % 94) as u8,
                };
                bases.iter().enumerate().map(value).collect()
            });
            let mut add = |kind: usize, i: usize, q: i32| {
                bins[kind].incrementBy(q, 1.0);
                if series[kind].len() == i {
                    series[kind].push(SeriesStats::new());
                }
                series[kind][i].add(f64::from(q));
            };
            for (i, &base) in bases.iter().enumerate() {
                for (letter, tag) in b"ACGT".iter().zip(&tags) {
                    if base != *letter {
                        add(1, i, i32::from(tag[i]) - 33);
                    }
                }
                add(0, i, i32::from(quals[i] as i8));
            }
            let record = read(0, &bases, &quals, tags.each_ref().map(|t| &t[..]));
            parts[n % 2].acceptRecord(&record, None).unwrap();
        }
        let [first, second] = parts.map(|part| part.hist.unwrap());
        for (kind, (mut all, part)) in first.into_iter().zip(&second).enumerate() {
            all.merge(part);
            let [name, mean] = names[kind];
            assert!(all.bins(name) == bins[kind]);
            let means = all.means(mean);
            assert_eq!(means.size(), series[kind].len() as i32);
            for (i, s) in series[kind].iter().enumerate() {
                let mean = means.get(&(i as i32)).unwrap().getValue();
                assert_eq!(mean.to_bits(), s.getMean().to_bits());
            }
        }
    }

    #[test]
    fn a_mean_divides_by_a_count_in_an_int() {
        let mut d = Distribution::new();
        d.sums = vec![6, 1];
        d.counts = vec![1 << 31, 1 << 32];
        let means = d.means("");
        assert_eq!(means.get(&0).unwrap().getValue(), 6.0 / f64::from(i32::MIN));
        assert!(means.get(&1).unwrap().getValue().is_nan());
    }

    #[test]
    fn sums_match_signed_quality_and_tag_exclusions() {
        let quals: Vec<_> = (0..=255u8).collect();
        let tags: [Vec<u8>; 4] =
            std::array::from_fn(|i| (0..256).map(|n| 33 + ((n + 17 * i) % 94) as u8).collect());
        for len in [
            0, 1, 3, 7, 8, 15, 16, 17, 31, 32, 33, 63, 64, 65, 99, 128, 255, 256,
        ] {
            let bases: Vec<u8> = b"ACGTNacgt".iter().copied().cycle().take(len).collect();
            for pf in [false, true] {
                let mut actual = collector();
                let flags = if pf { 0 } else { 512 };
                let record = read(
                    flags,
                    &bases,
                    &quals[..len],
                    tags.each_ref().map(|t| &t[..]),
                );
                actual.acceptRecord(&record, None).unwrap();
                let count = |values: &[i32]| {
                    [i32::MIN, 20, 30, 40].map(|limit| {
                        let n = values.iter().filter(|&&q| q >= limit).count() as i64;
                        [n, if pf { n } else { 0 }]
                    })
                };
                let own: Vec<_> = quals[..len].iter().map(|&q| i32::from(q as i8)).collect();
                // A tag counts where the read has another base. Lower case is another base.
                let mut others = Vec::new();
                for (letter, tag) in b"ACGT".iter().zip(&tags) {
                    let used = bases.iter().zip(tag).filter(|(base, _)| *base != letter);
                    others.extend(used.map(|(_, &q)| i32::from(q) - 33));
                }
                assert_eq!(actual.metrics.base.counts, count(&own));
                assert_eq!(actual.metrics.snv.counts, count(&others));
                let hist = actual.hist.unwrap();
                assert_eq!(
                    hist[0].scores.as_flattened().iter().sum::<i64>(),
                    own.len() as i64
                );
                assert_eq!(
                    hist[1].scores.as_flattened().iter().sum::<i64>(),
                    others.len() as i64
                );
                assert_eq!(hist[0].sums.len(), len);
            }
        }
    }

    #[test]
    fn a_tag_is_checked_only_where_it_counts() {
        for v in 0..=255_u8 {
            let own = read(0, b"A", b"!", [&[v], b"!", b"!", b"!"]);
            assert!(collector().acceptRecord(&own, None).is_ok());
            // The byte of a character beyond Latin-1 is '?', and that of one beyond ASCII is negative.
            let other = read(0, b"C", b"!", [&[v], b"!", b"!", b"!"]);
            let result = collector().acceptRecord(&other, None);
            assert_eq!(result.is_ok(), (33..=126).contains(&v), "{v}");
        }
        for n in [1, 15, 16, 17, 151] {
            let (bases, full) = (vec![b'N'; n], vec![b'~'; n]);
            let quals = vec![30; n];
            let mut good = collector();
            let record = read(0, &bases, &quals, [&full; 4]);
            good.acceptRecord(&record, None).unwrap();
            assert_eq!(good.metrics.snv.counts, [[4 * n as i64; 2]; 4]);
            let mut short = collector();
            let record = read(0, &bases, &quals, [&full, &full[1..], &full, &full]);
            let error = short.acceptRecord(&record, None).unwrap_err().to_string();
            let length = n - 1;
            assert!(
                error.contains(&format!("Index {length} out of bounds for length {length}")),
                "{error}"
            );
            // The failure at the first position comes first, whatever the tag.
            let mut wrong = full.clone();
            wrong[0] = b' ';
            let record = read(0, &bases, &quals, [&full, &full[1..], &full, &wrong]);
            let error = short.acceptRecord(&record, None).unwrap_err().to_string();
            assert_eq!(error.contains("out of bounds"), n == 1, "{error}");
            // A tag may end before bases that do not need it.
            let bases = vec![b'C'; n];
            let record = read(0, &bases, &quals, [&full, b"", &full, &full]);
            collector().acceptRecord(&record, None).unwrap();
        }
    }

    /// The getters read the text. A BAM file gives the packed bases and tags, and its records can be
    /// counted by jobs.
    #[test]
    fn a_bam_file_gives_the_metrics_of_its_text() {
        let directory = directory("snvq-yield");
        let sam = directory.join("reads.sam");
        let output = directory.join("metrics.txt").to_string_lossy().into_owned();
        let mut random = Random(3);
        let mut failed = 0;
        for round in 0..80 {
            let mut text = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n".to_owned();
            let reads = random.below(200);
            let bad = (round % 3 == 0).then(|| random.below(reads.max(1)));
            for i in 0..reads {
                let n = 1 + random.below(60) as usize;
                let mut letters = |of: &[u8], n: usize| -> String {
                    let mut letter = || of[random.below(of.len() as u32) as usize] as char;
                    (0..n).map(|_| letter()).collect()
                };
                let bases = letters(b"ACGTACGTACGTNR", n);
                let scores: Vec<u8> = (b'!'..=b'~').collect();
                let quals = letters(&scores, n);
                let mut tags = String::new();
                for key in ["qa", "qc", "qg", "qt"] {
                    let value = letters(&scores, n);
                    tags += &format!("\t{key}:Z:{value}");
                }
                if bad == Some(i) {
                    tags = match random.below(4) {
                        0 => tags.replace("\tqg", "\txg"),
                        1 => tags.replace("\tqg:Z:", "\tqg:Z: "),
                        _ => tags[..tags.len() - 1].to_owned(),
                    };
                }
                let flags = [0, 16, 256, 512, 2048][random.below(5) as usize];
                let place = i + 1;
                text += &format!(
                    "r{i}\t{flags}\tchr1\t{place}\t9\t{n}M\t*\t0\t0\t{bases}\t{quals}{tags}\n"
                );
            }
            std::fs::write(&sam, text).unwrap();
            let bam = to_bam(&sam);
            let [expected, found] = [&sam, &bam].map(|input| {
                let scan = SinglePassSamProgram {
                    input: input.to_str().unwrap(),
                    io: Default::default(),
                    assume_sorted: true,
                    stop_after: 0,
                };
                let mut command = CollectQualityYieldMetricsSNVQ {
                    output: &output,
                    headers: MetricsFile::new(),
                    alternate: (round % 5 == 4).then(|| "qc".to_owned()),
                    secondary: round % 2 == 0,
                    supplementary: round % 4 == 0,
                    histogram: round % 7 != 0,
                    collector: None,
                };
                let result = scan.doWork(&mut command);
                let result = result.map_err(|e| crate::helpers::uncaught::describe(&*e));
                result.map(|()| std::fs::read_to_string(&output).unwrap())
            });
            failed += usize::from(expected.is_err());
            assert_eq!(found, expected, "{round}");
        }
        std::fs::remove_dir_all(directory).unwrap();
        assert!((3..27).contains(&failed), "{failed}");
    }
}
