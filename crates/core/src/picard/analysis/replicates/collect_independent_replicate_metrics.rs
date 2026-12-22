//! Standalone port of picard/analysis/replicates/CollectIndependentReplicateMetrics.java.
// Copyright (c) 2016 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]
use super::independent_replicate_metric::Counts;
use crate::{
    helpers::hts_records::AlignmentIo,
    picard::{
        cmdline::command_line_program::NativeResult, metrics::multilevel_metrics::MetricBean,
    },
};
use ruhtsjdk::htsjdk::samtools::{
    BAMFileReaderError, BAMFileSpan, BAMIndexError, BAMIteratorFilter,
    BAMQueryMultipleIntervalsIteratorFilter, BAMRecordCodec, DuplicateSet, DuplicateSetIterator,
    FactorySamReader, FilteringIteratorState, QueryInterval, SAMFileHeader, SAMRecord,
    SAMRecordComparator, SAMRecordDuplicateComparator, SAMRecordError, SAMUtils, SamReadIterator,
    SamReader, SamReaderError, SamReaderFactory, SamReaderFactoryOption, SamReaderIndexing,
    metrics::{MetricHistogramKey, MetricsFile},
    util::PeekableIterator,
    util::SequenceUtil,
    util::{ComparableTuple, FormatUtil, Histogram, HistogramKey, IOUtil, SortingCollection},
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::Allele,
    vcf::{VCFFileReader, VCFReader},
};
use std::{cell::OnceCell, collections::BTreeMap, sync::Arc};

// Keep the exception chain for codecs that wrap lower-level VCF errors.
fn vcf_error(err: std::io::Error) -> String {
    use ruhtsjdk::htsjdk::{tribble::TribbleException, variant::vcf::VCFCodecError};
    let mut result = String::new();
    let mut cause: Option<&(dyn std::error::Error + 'static)> = Some(&err);
    while let Some(e) = cause {
        let class = if let Some(t) = e.downcast_ref::<TribbleException>() {
            Some(t.getClassName())
        } else {
            e.downcast_ref::<VCFCodecError>()
                .map(VCFCodecError::className)
        };
        if let Some(class) = class {
            if !result.is_empty() {
                result.push_str("\nCaused by: ");
            }
            result.push_str(&format!("{class}: {e}"));
        }
        cause = if let Some(inner) = e.downcast_ref::<std::io::Error>() {
            inner
                .get_ref()
                .map(|x| x as &(dyn std::error::Error + 'static))
        } else {
            e.source()
        };
    }
    if result.is_empty() {
        err.to_string()
    } else {
        result
    }
}

pub struct CollectIndependentReplicateMetrics<'a> {
    pub input: &'a str,
    pub vcf: &'a str,
    pub output: &'a str,
    pub matrix: Option<&'a str>,
    pub sample: Option<String>,
    pub mq: i32,
    pub gq: i32,
    pub bq: i32,
    pub barcode_bq: i32,
    pub tag: &'a str,
    pub quality: &'a str,
    pub stop: i32,
    pub paired: bool,
    pub step: i32,
    pub io: AlignmentIo,
    pub headers: MetricsFile<i32>,
}

#[derive(Default)]
struct Metrics {
    counts: Counts,
    balance: BTreeMap<i8, i64>,
    diff: BTreeMap<i8, i64>,
    same: BTreeMap<i8, i64>,
    confusion: BTreeMap<(String, String), (i64, i8)>,
}

// The two Picard histograms have nonstandard key classes. Let MetricsFile
// serialize headers, numbers, empty columns and the union of nonempty bins.
#[derive(Clone)]
struct ByteKey(i8);
impl HistogramKey for ByteKey {
    fn histogramCompare(&self, r: &Self) -> i32 {
        self.0.histogramCompare(&r.0)
    }
    fn histogramHashCode(&self) -> i32 {
        self.0.histogramHashCode()
    }
    fn histogramText(&self) -> String {
        self.0.to_string()
    }
    fn histogramNumber(&self) -> Option<f64> {
        Some(self.0.into())
    }
}
impl MetricHistogramKey for ByteKey {
    fn className() -> &'static str {
        "java.lang.Byte"
    }
    fn parseKey(_: &FormatUtil, s: &str) -> Result<Self, String> {
        s.parse::<i8>().map(Self).map_err(|e| e.to_string())
    }
}
#[derive(Clone)]
struct BarcodePair(ComparableTuple<String, String>);
impl HistogramKey for BarcodePair {
    fn histogramCompare(&self, r: &Self) -> i32 {
        self.0.compareTo(&r.0)
    }
    fn histogramHashCode(&self) -> i32 {
        self.0.hashCode()
    }
    fn histogramText(&self) -> String {
        self.0.toString()
    }
}
impl MetricHistogramKey for BarcodePair {
    fn className() -> &'static str {
        "htsjdk.samtools.util.ComparableTuple"
    }
    fn parseKey(_: &FormatUtil, s: &str) -> Result<Self, String> {
        let (a, b) = s
            .strip_prefix('[')
            .and_then(|s| s.strip_suffix(']'))
            .and_then(|s| s.split_once(", "))
            .ok_or("Invalid comparable tuple")?;
        Ok(Self(ComparableTuple::new(a.to_owned(), b.to_owned())))
    }
}
impl Metrics {
    fn write(&self, job: &CollectIndependentReplicateMetrics<'_>) -> NativeResult<()> {
        let mut out = MetricsFile::<ByteKey>::new();
        for h in job.headers.getHeaders() {
            out.addHeader(h.clone());
        }
        out.addMetric(self.counts.metric().to_metric_base());
        for (key, label, values) in [
            ("alleleBalance", "alleleBalanceCount", &self.balance),
            ("editDistance", "diffAllelesCount", &self.diff),
            ("editDistance", "sameAllelesCount", &self.same),
        ] {
            let mut hist = Histogram::withLabels(key, label);
            for (&k, &v) in values {
                hist.incrementBy(ByteKey(k), v as f64);
            }
            out.addHistogram(hist);
        }
        out.writeFile(job.output)?;
        if let Some(path) = job.matrix {
            let mut matrix = MetricsFile::<BarcodePair>::new();
            for h in job.headers.getHeaders() {
                matrix.addHeader(h.clone());
            }
            let mut counts = Histogram::withLabels("ConfusionUMI", "Count");
            let mut edits = Histogram::withLabels("ConfusionUMI", "EditDistance");
            for ((a, b), &(n, dist)) in &self.confusion {
                let key = BarcodePair(ComparableTuple::new(a.clone(), b.clone()));
                counts.incrementBy(key.clone(), n as f64);
                edits.incrementBy(key, dist.into());
            }
            matrix.addHistogram(counts);
            matrix.addHistogram(edits);
            matrix.writeFile(path)?;
        }
        Ok(())
    }
}
// The cache loads a whole reference. Its last linear entry can be
// truncated even when all queried entries are intact. Only on underflow
// while filling the cache, ask the same open BAI for the narrow ranges
// that stock reads. No BAM iterator has started yet.
fn with_query<R>(
    reader: &mut FactorySamReader<'_>,
    intervals: &[QueryInterval],
    consume: impl FnOnce(SamReadIterator<'_>) -> R,
) -> Result<R, SamReaderError> {
    // An error opening the index itself must propagate without a retry.
    reader.getIndex()?;
    let failure = match reader.query(intervals, false) {
        Ok(rows) => return Ok(consume(rows)),
        Err(e @ SamReaderError::Bam(BAMFileReaderError::Index(_)))
            if e.className() == "java.nio.BufferUnderflowException" =>
        {
            e
        }
        Err(e) => return Err(e),
    };
    let Some(bai) = reader.getBrowseableIndex()?.asCachedBAI() else {
        return Err(failure);
    };
    let mut spans = Vec::with_capacity(intervals.len());
    for q in intervals {
        let chunks = match bai.query(q.referenceIndex, q.start, q.end)? {
            Some(content) => content
                .getChunksOverlapping(q.start, q.end)
                .map_err(BAMIndexError::Index)?,
            None => None,
        };
        spans.push(chunks.map(BAMFileSpan::fromChunks));
    }
    let mut rows = reader.iteratorForSpan(&BAMFileSpan::merge(&mut spans))?;
    let mut filter = BAMQueryMultipleIntervalsIteratorFilter::new(intervals, false);
    let matches = std::iter::from_fn(move || {
        loop {
            let row = match rows.next()? {
                Ok(row) => row,
                Err(e) => return Some(Err(e)),
            };
            match filter.compareToFilter(&row) {
                Ok(FilteringIteratorState::MATCHES_FILTER) => return Some(Ok(row)),
                Ok(FilteringIteratorState::CONTINUE_ITERATION) => continue,
                Ok(FilteringIteratorState::STOP_ITERATION) => {
                    rows.close();
                    return None;
                }
                Err(e) => return Some(Err(e.into())),
            }
        }
    });
    Ok(consume(SamReadIterator::new(PeekableIterator::new(
        matches,
    ))))
}

struct Site {
    interval: QueryInterval,
    alleles: Vec<Allele>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SetClassification {
    Other,
    Different,
    Alt,
    Ref,
}

impl CollectIndependentReplicateMetrics<'_> {
    fn isCleanlyBefore(lhs: &QueryInterval, rhs: &QueryInterval) -> bool {
        !lhs.overlaps(rhs) && lhs.compareTo(rhs) < 0
    }
    fn classifySet(n_ref: i32, n_alt: i32, n_other: i32) -> NativeResult<SetClassification> {
        Ok(if n_other != 0 {
            SetClassification::Other
        } else if n_alt > 0 && n_ref > 0 {
            SetClassification::Different
        } else if n_ref == 0 {
            SetClassification::Alt
        } else if n_alt == 0 {
            SetClassification::Ref
        } else {
            return Err("java.lang.IllegalAccessError: shouldn't be here!".into());
        })
    }
    fn queryIntervalFromSamRecord(record: &SAMRecord) -> NativeResult<QueryInterval> {
        Ok(QueryInterval::new(
            record.getReferenceIndex()?,
            record.getStart(),
            record.getEnd()?,
        )?)
    }
    fn calculateEditDistance(lhs: &str, rhs: &str) -> NativeResult<i8> {
        let a = lhs.encode_utf16();
        let b = rhs.encode_utf16();
        if a.clone().count() != b.clone().count() {
            return Err(format!("java.lang.IllegalArgumentException: lengths of strings must equal, found '{lhs}' and '{rhs}'.").into());
        }
        Ok(a.zip(b).filter(|(x, y)| x != y).count() as i8)
    }
    fn getQueryIntervalsMap(&self, vcf: &str) -> NativeResult<Vec<Site>> {
        let sample = self.sample.as_deref().ok_or("Missing sample")?;
        let mut reader = VCFFileReader::withRequirement(vcf, false).map_err(vcf_error)?;
        let mut indices = BTreeMap::new();
        for contig in reader.getFileHeader().getContigLines() {
            indices.insert(contig.getID().to_owned(), contig.getContigIndex());
        }
        let mut sites = BTreeMap::new();
        for row in reader.iterator().map_err(vcf_error)? {
            let vc = row.map_err(vcf_error)?;
            if !vc.isSNP() || vc.isFiltered() {
                continue;
            }
            let gt = vc
                .getGenotype(sample)?
                .ok_or_else(|| format!("Cannot find sample requested: {sample}"))?;
            if gt.getGQ() < self.gq || !gt.isHet() {
                continue;
            }
            let &idx=indices.get(vc.getContig()).ok_or(r#"java.lang.NullPointerException: Cannot invoke "java.lang.Integer.intValue()" because the return value of "java.util.Map.get(Object)" is null"#)?;
            let interval = QueryInterval::new(idx, vc.getStart(), vc.getEnd())?;
            sites.insert(
                (idx, interval.start, interval.end),
                Site {
                    interval,
                    alleles: gt.getAlleles().to_vec(),
                },
            );
        }
        reader.close().map_err(vcf_error)?;
        Ok(sites.into_values().collect())
    }
    pub fn doWork(&mut self) -> NativeResult<i32> {
        IOUtil::assertFileIsReadable(self.vcf).map_err(|e| format!("{}: {e}", e.className()))?;
        IOUtil::assertFileIsReadable(self.input).map_err(|e| format!("{}: {e}", e.className()))?;
        let mut reader = self.io.reader(self.input)?;
        SamReaderFactory::makeDefault()
            .enable([SamReaderFactoryOption::CACHE_FILE_BASED_INDEXES])
            .reapplyOptions(&mut reader)?;
        if !reader.hasIndex() {
            return Err("picard.PicardException: INPUT file must have an index.".into());
        }
        IOUtil::assertFileIsWritable(self.output).map_err(|e| format!("{}: {e}", e.className()))?;
        if let Some(p) = self.matrix {
            IOUtil::assertFileIsWritable(p).map_err(|e| format!("{}: {e}", e.className()))?;
        }
        let v = VCFFileReader::withRequirement(self.vcf, false).map_err(vcf_error)?;
        let header = reader.getSharedFileHeader().ok_or("missing SAM header")?;
        let vh = v.getFileHeader();
        let dict = vh.getSequenceDictionary()?;
        if let Err(e) = SequenceUtil::assertSequenceDictionariesEqual(
            header.getSequenceDictionary(),
            dict.as_ref(),
        ) {
            let a = std::path::absolute(self.input)?;
            let b = std::path::absolute(self.vcf)?;
            return Err(format!("picard.PicardException: Sequence dictionary for ({}) does not match sequence dictionary for ({})\nCaused by: {}: {}",a.display(),b.display(),e.className(),e.getMessage()).into());
        }
        let samples = vh.getSampleNamesInOrder().unwrap_or_default();
        if let Some(sample) = &self.sample {
            if !samples.contains(sample) {
                return Err(format!("java.lang.IllegalArgumentException: When sample is not null, VCF must contain supplied sample. Cannot find sample {sample} in vcf.").into());
            }
        } else {
            let [only] = samples else {
                return Err(format!("java.lang.IllegalArgumentException: When sample is null, VCF must have exactly 1 sample. found {}",samples.len()).into());
            };
            self.sample = Some(only.clone());
        }
        let sites = self.getQueryIntervalsMap(self.vcf)?;
        let mut intervals: Vec<_> = sites.iter().map(|s| s.interval).collect();
        let intervals = QueryInterval::optimizeIntervals(&mut intervals);
        let mut collector = Collector {
            options: self,
            report: Metrics::default(),
            pending: sites.into_iter(),
            current: None,
            locus: Counts::default(),
            usable: true,
            new_locus: false,
            count: 0,
        };
        with_query(&mut reader, &intervals, |it| collector.collect(header, it))
            .map_err(|e| format!("{}: {e}", e.className()))??;
        if collector.usable && collector.new_locus {
            collector.report.counts.merge(&collector.locus);
        } else {
            collector.report.counts.third = collector.report.counts.third.wrapping_add(1);
        }
        collector.report.write(self)?;
        Ok(0)
    }
}

struct Collector<'a, 'b> {
    options: &'a CollectIndependentReplicateMetrics<'b>,
    report: Metrics,
    pending: std::vec::IntoIter<Site>,
    current: Option<Site>,
    locus: Counts,
    usable: bool,
    new_locus: bool,
    count: i64,
}
impl Collector<'_, '_> {
    // Keep the configured spill limit and temporary directory local to the command.
    fn collect(
        &mut self,
        header: Arc<SAMFileHeader>,
        mut it: SamReadIterator<'_>,
    ) -> NativeResult<()> {
        let cmp = Arc::new(SAMRecordDuplicateComparator::withHeader(&header));
        let failed = OnceCell::<SAMRecordError>::new();
        let compare = |a: &SAMRecord, b: &SAMRecord| {
            if failed.get().is_some() {
                return 0;
            }
            cmp.compare(a, b).unwrap_or_else(|e| {
                let _ = failed.set(e);
                0
            })
        };
        let check = || -> NativeResult<()> {
            if let Some(err) = failed.get() {
                return Err(format!(
                    "{}: {}",
                    err.className(),
                    err.getMessageOrNull().unwrap_or_default()
                )
                .into());
            }
            Ok(())
        };
        let io = &self.options.io;
        let dir = io.tmp.clone().unwrap_or_else(std::env::temp_dir);
        let mut sort = SortingCollection::newInstanceFromPaths(
            BAMRecordCodec::new(header.clone()),
            compare,
            io.max_records.unwrap_or(500_000),
            [dir],
        )?;
        // PeekableIterator and FilteringSamIterator each read one record ahead.
        let mut lookahead = it
            .next()
            .transpose()
            .map_err(|e| format!("{}: {e}", e.className()))?;
        let mut accepted = || -> NativeResult<Option<SAMRecord>> {
            while let Some(r) = lookahead.take() {
                lookahead = it
                    .next()
                    .transpose()
                    .map_err(|e| format!("{}: {e}", e.className()))?;
                if !r.getReadUnmappedFlag()
                    && !r.isSecondaryOrSupplementary()
                    && r.getMappingQuality() >= self.options.mq
                    && (!self.options.paired
                        || (r.getReadPairedFlag() && !r.getMateUnmappedFlag()?))
                {
                    return Ok(Some(r));
                }
            }
            Ok(None)
        };
        let mut next = accepted()?;
        while let Some(r) = next {
            next = accepted()?;
            let result = sort.add(r);
            check()?;
            result?;
        }
        it.close();
        let sorted = sort.iterator();
        check()?;
        let sets = DuplicateSetIterator::withComparator(sorted?, header, true, Some(cmp.clone()))?;
        check()?;
        for set in sets {
            check()?;
            if !self.accept(set?)? {
                break;
            }
        }
        Ok(())
    }
    // The last locus is handled separately. Only intermediate loci are
    // tested for both alleles and added to the balance histogram.
    fn advance(&mut self, span: &QueryInterval) {
        if !self.usable
            || self.current.as_ref().is_some_and(|s| {
                CollectIndependentReplicateMetrics::isCleanlyBefore(&s.interval, span)
            })
        {
            if !self.usable {
                self.report.counts.third = self.report.counts.third.wrapping_add(1);
            }
            self.current = None;
        }
        while self.pending.len() > 0
            && self.current.as_ref().is_none_or(|s| {
                CollectIndependentReplicateMetrics::isCleanlyBefore(&s.interval, span)
            })
        {
            if self.locus.reference == 0 || self.locus.alternate == 0 {
                self.usable = false;
            }
            if self.usable && self.new_locus {
                self.report.counts.merge(&self.locus);
                let alt = self.locus.alternate;
                let balance = (100. * (alt as f64 + 0.5)
                    / alt.wrapping_add(self.locus.reference).wrapping_add(1) as f64)
                    .round() as i64 as i8;
                *self.report.balance.entry(balance).or_default() += 1;
                self.new_locus = false;
            }
            self.current = self.pending.next();
            self.locus = Counts {
                sites: 1,
                ..Counts::default()
            };
            self.usable = true;
        }
        self.new_locus = true;
    }

    fn accept(&mut self, mut set: DuplicateSet) -> NativeResult<bool> {
        let rep = set.getRepresentative().ok_or("empty duplicate set")?;
        let span = CollectIndependentReplicateMetrics::queryIntervalFromSamRecord(rep)?;
        self.count = self.count.wrapping_add(1);
        if self.options.step == 0 {
            return Err("java.lang.ArithmeticException: / by zero".into());
        }
        self.advance(&span);
        let Some(site) = &self.current else {
            return Ok(false);
        };
        let size = set.size();
        let m = &mut self.locus;
        m.reads = m.reads.wrapping_add(size);
        if size > 1 {
            m.sets = m.sets.wrapping_add(1);
        }
        match size {
            2 => m.doubles = m.doubles.wrapping_add(1),
            3 => m.triples = m.triples.wrapping_add(1),
            4.. => m.big = m.big.wrapping_add(size),
            _ => {}
        }
        let reads = set.getRecords()?;
        let (mut reference, mut alt, mut other) = (0i32, 0i32, 0i32);
        for r in reads {
            let pos = r.getReadPositionAtReferencePosition(site.interval.start)?;
            if pos == 0 {
                return Ok(true);
            }
            let offset = (pos - 1) as usize;
            let qual = r.getBaseQualities().unwrap_or_default();
            let bases = r.getReadBases().unwrap_or_default();
            let at = |values: &[u8]| {
                values.get(offset).copied().ok_or_else(||format!("java.lang.ArrayIndexOutOfBoundsException: Index {offset} out of bounds for length {}",values.len()))
            };
            if i32::from(at(qual)? as i8) <= self.options.bq {
                return Ok(true);
            }
            let allele = Allele::createAlternateByte(at(bases)?)?;
            let [a, b, ..] = site.alleles.as_slice() else {
                return Err("heterozygote without two alleles".into());
            };
            if a.basesMatchAllele(&allele) {
                reference = reference.wrapping_add(1);
            } else if b.basesMatchAllele(&allele) {
                alt = alt.wrapping_add(1);
            } else {
                other = other.wrapping_add(1);
                self.usable = false;
            }
        }
        m.reference = m.reference.wrapping_add(reference);
        m.alternate = m.alternate.wrapping_add(alt);
        if size != 2 && size != 3 {
            return Ok(true);
        }
        let class = CollectIndependentReplicateMetrics::classifySet(reference, alt, other)?;
        match size {
            2 => self.double(reads, class)?,
            3 => match class {
                SetClassification::Other => m.mismatch3 = m.mismatch3.wrapping_add(1),
                SetClassification::Different => m.diff3 = m.diff3.wrapping_add(1),
                SetClassification::Alt => m.alternate3 = m.alternate3.wrapping_add(1),
                SetClassification::Ref => m.reference3 = m.reference3.wrapping_add(1),
            },
            _ => return Ok(true),
        }
        Ok(self.options.stop <= 0 || self.count <= i64::from(self.options.stop))
    }

    fn double(&mut self, reads: &[SAMRecord], class: SetClassification) -> NativeResult<()> {
        let m = &mut self.locus;
        let mut good = true;
        for r in reads {
            let q = r
                .getStringAttribute(self.options.quality)
                .map_err(|e| format!("{}: {e}", e.className()))?
                .unwrap_or_default();
            if SAMUtils::fastqToPhred(q)
                .map_err(|e| format!("{}: {e}", e.className()))?
                .is_some_and(|scores| {
                    scores
                        .iter()
                        .any(|&s| i32::from(s) < self.options.barcode_bq)
                })
            {
                good = false;
                break;
            }
        }
        if good {
            m.good = m.good.wrapping_add(1);
        } else {
            m.bad = m.bad.wrapping_add(1);
        }
        let mut tags = Vec::new();
        for r in reads {
            tags.push(
                r.getStringAttribute(self.options.tag)
                    .map_err(|e| format!("{}: {e}", e.className()))?
                    .unwrap_or_default(),
            );
        }
        let (a, b) = (tags[0], tags[1]);
        let mut orientation = [false; 2];
        for (i, r) in reads.iter().enumerate() {
            orientation[i] = !r.getReadPairedFlag() || r.getFirstOfPairFlag()?;
        }
        let distance = CollectIndependentReplicateMetrics::calculateEditDistance(a, b)?;
        if good && distance != 0 {
            if orientation[0] == orientation[1] {
                m.co = m.co.wrapping_add(1);
            } else {
                m.contra = m.contra.wrapping_add(1);
            }
        }
        match class {
            SetClassification::Different => {
                m.diff2 = m.diff2.wrapping_add(1);
                if good {
                    *self.report.diff.entry(distance).or_default() += 1;
                    if distance == 0 {
                        m.umi_same_diff = m.umi_same_diff.wrapping_add(1);
                    } else {
                        m.umi_diff_diff = m.umi_diff_diff.wrapping_add(1);
                    }
                }
            }
            SetClassification::Other => m.mismatch2 = m.mismatch2.wrapping_add(1),
            SetClassification::Alt | SetClassification::Ref => {
                if matches!(class, SetClassification::Alt) {
                    m.alternate2 = m.alternate2.wrapping_add(1);
                } else {
                    m.reference2 = m.reference2.wrapping_add(1);
                }
                if good {
                    *self.report.same.entry(distance).or_default() += 1;
                    self.report
                        .confusion
                        .entry((a.into(), b.into()))
                        .or_insert((0, distance))
                        .0 += 1;
                    if distance == 0 {
                        m.umi_same_same = m.umi_same_same.wrapping_add(1);
                    } else {
                        m.umi_diff_same = m.umi_diff_same.wrapping_add(1);
                    }
                }
            }
        }
        Ok(())
    }
}
