//! Standalone port of picard/analysis/replicates/CollectIndependentReplicateMetrics.java.
// Copyright (c) 2016 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]
use super::independent_replicate_metric::Counts;
use crate::helpers::exceptions;
use crate::helpers::paths::absolute_path;
use crate::picard::util::sequence_dictionary_utils::SequenceDictionaryUtils;
use crate::{
    helpers::{
        arguments::Late,
        hts_records::AlignmentIo,
        lifecycle,
        progress::{RecordForms, progress_logger, progress_logger_from_option},
    },
    picard::{
        cmdline::command_line_program::NativeResult, metrics::multilevel_metrics::MetricBean,
    },
};
use ruhtsjdk::htsjdk::samtools::{
    BAMFileReaderError, BAMFileSpan, BAMIteratorFilter, BAMQueryMultipleIntervalsIteratorFilter,
    BAMRecordCodec, DuplicateSet, DuplicateSetIterator, FactorySamReader, FilteringIteratorState,
    QueryInterval, SAMFileHeader, SAMRecord, SAMRecordComparator, SAMRecordDuplicateComparator,
    SAMRecordError, SAMUtils, SamReadIterator, SamReader, SamReaderError, SamReaderFactory,
    SamReaderFactoryOption, SamReaderIndexing,
    metrics::{MetricHistogramKey, MetricsFile},
    util::PeekableIterator,
    util::{
        ComparableTuple, FormatUtil, Histogram, HistogramKey, IOUtil, Log, ProgressLogger,
        SortingCollection,
    },
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::Allele,
    vcf::{VCFFileReader, VCFReader},
};
use rupicard_jdk::java::lang::throwable::JavaException;
use rupicard_jdk::java::util::comparator_tree::ComparatorTree;
use std::{
    collections::BTreeMap,
    sync::{Arc, OnceLock},
};

const CLASS: &str = "CollectIndependentReplicateMetrics";

pub struct CollectIndependentReplicateMetrics<'a> {
    pub input: &'a str,
    pub vcf: &'a str,
    pub output: &'a str,
    pub matrix: Option<&'a str>,
    pub sample: Option<String>,
    pub mq: Late<i32>,
    pub gq: Late<i32>,
    pub bq: Late<i32>,
    pub barcode_bq: Late<i32>,
    pub tag: Late<&'a str>,
    pub quality: Late<&'a str>,
    pub stop: Late<i32>,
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
        out.writeFile(job.output)
            .map_err(|e| exceptions::metrics_file(job.output, e))?;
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
            matrix
                .writeFile(path)
                .map_err(|e| exceptions::metrics_file(path, e))?;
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
            Some(content) => content.getChunksOverlapping(q.start, q.end)?,
            None => None,
        };
        spans.push(chunks.map(BAMFileSpan::fromChunks));
    }
    let mut rows = reader.iteratorForSpan(&BAMFileSpan::merge(&mut spans)?)?;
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
    /// What Picard's map returns for the interval.
    alleles: Option<Vec<Allele>>,
}

impl Site {
    /// The entries of Picard's `TreeMap`, where a later site replaces the alleles of an equal one.
    fn in_order(mut sites: Vec<Self>) -> Vec<Self> {
        if sites
            .iter()
            .all(|s| s.interval.start.min(s.interval.end) >= 0)
        {
            sites.sort_by(|a, b| a.interval.compareTo(&b.interval).cmp(&0));
            sites.dedup_by(|later, kept| {
                let equal = later.interval == kept.interval;
                if equal {
                    std::mem::swap(later, kept);
                }
                equal
            });
            return sites;
        }
        // The differences of positions can overflow, so the order depends on the steps of the tree.
        let compare = |a: &(QueryInterval, usize), b: &(QueryInterval, usize)| a.0.compareTo(&b.0);
        let mut tree = ComparatorTree::new();
        for i in 0..sites.len() {
            let key = (sites[i].interval, i);
            if let Some(&(_, first)) = tree.get(&key, compare) {
                sites.swap(first, i);
            } else {
                tree.insert(key, compare);
            }
        }
        // A look-up can miss a site of the tree, or find its other entry if it is there twice.
        let found: Vec<_> = (0..sites.len())
            .map(|i| tree.get(&(sites[i].interval, i), compare).map(|&(_, i)| i))
            .collect();
        std::iter::from_fn(|| tree.poll_first())
            .map(|(interval, i)| Self {
                interval,
                alleles: found[i].and_then(|i| sites[i].alleles.clone()),
            })
            .collect()
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SetClassification {
    Other,
    Different,
    Alt,
    Ref,
}
impl SetClassification {
    /// `name()` of the constant in Java.
    fn name(self) -> &'static str {
        match self {
            Self::Other => "MISMATCHING_ALLELE",
            Self::Different => "DIFFERENT_ALLELES",
            Self::Alt => "ALTERNATE_ALLELE",
            Self::Ref => "REFERENCE_ALLELE",
        }
    }
}

/// `toString()` of a list in Java.
/// The text of a Java list, or `null`.
fn list(items: Option<&[impl ToString]>) -> String {
    let Some(items) = items else {
        return "null".to_owned();
    };
    let items: Vec<_> = items.iter().map(ToString::to_string).collect();
    format!("[{}]", items.join(", "))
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
            return Err(
                exceptions::error("java.lang.IllegalAccessError", "shouldn't be here!").into(),
            );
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
            return Err(exceptions::error(
                "java.lang.IllegalArgumentException",
                format!("lengths of strings must equal, found '{lhs}' and '{rhs}'."),
            )
            .into());
        }
        Ok(a.zip(b).filter(|(x, y)| x != y).count() as i8)
    }
    fn getQueryIntervalsMap(&self, vcf: &str) -> NativeResult<Vec<Site>> {
        let sample = self.sample.as_deref().ok_or("Missing sample")?;
        let mut reader = VCFFileReader::withRequirement(vcf, false)?;
        let mut indices = BTreeMap::new();
        for contig in reader.getFileHeader().getContigLines() {
            indices.insert(contig.getID().to_owned(), contig.getContigIndex());
        }
        let minimum = self.gq.clone()?;
        let mut sites = Vec::new();
        for row in reader.iterator()? {
            let vc = row?;
            if !vc.isSNP() || vc.isFiltered() {
                continue;
            }
            let gt = vc
                .getGenotype(sample)?
                .ok_or_else(|| format!("Cannot find sample requested: {sample}"))?;
            if gt.getGQ() < minimum || !gt.isHet() {
                continue;
            }
            let &idx=indices.get(vc.getContig()).ok_or_else(|| exceptions::error("java.lang.NullPointerException", r#"Cannot invoke "java.lang.Integer.intValue()" because the return value of "java.util.Map.get(Object)" is null"#))?;
            let interval = QueryInterval::new(idx, vc.getStart(), vc.getEnd())?;
            sites.push(Site {
                interval,
                alleles: Some(gt.getAlleles().to_vec()),
            });
        }
        reader.close()?;
        Ok(Site::in_order(sites))
    }
    pub fn doWork(&mut self) -> NativeResult<i32> {
        let log = lifecycle::log(CLASS);
        IOUtil::assertFileIsReadable(self.vcf)?;
        IOUtil::assertFileIsReadable(self.input)?;
        let mut reader = self.io.reader(self.input)?;
        SamReaderFactory::makeDefault()
            .enable([SamReaderFactoryOption::CACHE_FILE_BASED_INDEXES])
            .reapplyOptions(&mut reader)?;
        if !reader.hasIndex() {
            return Err(exceptions::error(
                "picard.PicardException",
                "INPUT file must have an index.",
            )
            .into());
        }
        IOUtil::assertFileIsWritable(self.output)?;
        if let Some(p) = self.matrix {
            IOUtil::assertFileIsWritable(p)?;
        }
        let v = VCFFileReader::withRequirement(self.vcf, false)?;
        let header = reader.getSharedFileHeader().ok_or("missing SAM header")?;
        let vh = v.getFileHeader();
        let dict = vh.getSequenceDictionary()?;
        SequenceDictionaryUtils::assertSequenceDictionariesEqual(
            Some(header.getSequenceDictionary()),
            &absolute_path(self.input.as_ref()).to_string_lossy(),
            dict.as_ref(),
            &absolute_path(self.vcf.as_ref()).to_string_lossy(),
        )?;
        let samples = vh.getSampleNamesInOrder().unwrap_or_default();
        if let Some(sample) = &self.sample {
            if !samples.contains(sample) {
                return Err(exceptions::error("java.lang.IllegalArgumentException", format!("When sample is not null, VCF must contain supplied sample. Cannot find sample {sample} in vcf.")).into());
            }
        } else {
            let [only] = samples else {
                return Err(exceptions::error(
                    "java.lang.IllegalArgumentException",
                    format!(
                        "When sample is null, VCF must have exactly 1 sample. found {}",
                        samples.len()
                    ),
                )
                .into());
            };
            self.sample = Some(only.clone());
            log.info(["No SAMPLE given, using sample from VCF: ", only]);
        }
        let sites = self.getQueryIntervalsMap(self.vcf)?;
        log.info([format!("Found {} heterozygous sites in VCF.", sites.len())]);
        log.info(["Querying BAM for sites."]);
        let mut intervals: Vec<_> = sites.iter().map(|s| s.interval).collect();
        let intervals = QueryInterval::optimizeIntervals(&mut intervals)
            .map_err(exceptions::illegal_argument)?;
        let mut collector = Collector {
            options: self,
            report: Metrics::default(),
            pending: sites.into_iter(),
            current: None,
            locus: Counts::default(),
            usable: true,
            new_locus: false,
            log,
            third_alleles: 0,
            offender: None,
        };
        with_query(&mut reader, &intervals, |it| collector.collect(header, it))??;
        if collector.usable && collector.new_locus {
            collector.report.counts.merge(&collector.locus);
            let sites = collector.report.counts.sites;
            collector
                .log
                .debugLazy(|| format!("Merged final metric. nSites:{sites}"));
        } else {
            let third = collector.report.counts.third.wrapping_add(1);
            collector.report.counts.third = third;
            collector.log.debugLazy(|| {
                format!("didn't merge last metric, due to 3rd allele: nThreeAllelesSites ={third}")
            });
        }
        collector.log.info(["Iteration done. Emitting metrics."]);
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
    log: Log,
    /// How many loci had a third allele.
    third_alleles: i32,
    /// The last third allele, and the name of its read.
    offender: Option<(Allele, Option<String>)>,
}
impl Collector<'_, '_> {
    // Equivalence: EQP-SORT-USERS
    // Keep the configured spill limit and temporary directory local to the command.
    fn collect(
        &mut self,
        header: Arc<SAMFileHeader>,
        mut it: SamReadIterator<'_>,
    ) -> NativeResult<()> {
        let cmp = Arc::new(SAMRecordDuplicateComparator::withHeader(&header));
        let failed = Arc::new(OnceLock::<SAMRecordError>::new());
        let check = || -> NativeResult<()> {
            if let Some(err) = failed.get() {
                return Err(exceptions::record_error(err.clone()).into());
            }
            Ok(())
        };
        let io = &self.options.io;
        let dir = io.tmp.clone().unwrap_or_else(std::env::temp_dir);
        let minimum = self.options.mq.clone()?;
        // PeekableIterator and FilteringSamIterator each read one record ahead.
        let mut lookahead = it.next().transpose()?;
        let mut accepted = || -> NativeResult<Option<SAMRecord>> {
            while let Some(r) = lookahead.take() {
                lookahead = it.next().transpose()?;
                if !r.getReadUnmappedFlag()
                    && !r.isSecondaryOrSupplementary()
                    && r.getMappingQuality() >= minimum
                    && (!self.options.paired
                        || (r.getReadPairedFlag() && !r.getMateUnmappedFlag()?))
                {
                    return Ok(Some(r));
                }
            }
            Ok(None)
        };
        let mut next = accepted()?;
        self.log.info(["Queried BAM, getting duplicate sets."]);
        // These messages and the sorting are those of `DuplicateSetIterator`.
        let mut progress = progress_logger(CLASS, 100_000, "Processed", "records");
        self.log.info(["Duplicate set iterator initializing."]);
        let comparator = cmp.clone();
        let mut sort = SortingCollection::newFallible(
            BAMRecordCodec::new(header.clone()),
            move |a: &SAMRecord, b: &SAMRecord| comparator.compare(a, b),
            failed.clone(),
            io.max_records.unwrap_or(500_000),
            [dir],
        )?;
        while let Some(r) = next {
            next = accepted()?;
            progress.addAndRecord(r, |r| -> NativeResult<()> {
                let result = sort.add(r);
                check()?;
                Ok(result?)
            })?;
        }
        it.close();
        let sorted = sort.iterator();
        check()?;
        let sorted = sorted?;
        self.log.info(["Duplicate set iterator initialized."]);
        let sets = DuplicateSetIterator::withComparator(sorted, header, true, Some(cmp.clone()))?;
        check()?;
        self.log.info(["Starting iteration on reads"]);
        let step = self.options.step;
        let mut progress = progress_logger_from_option(CLASS, step, "examined", "duplicate sets");
        for set in sets {
            check()?;
            if !self.accept(set?, &mut progress)? {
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
                self.third_alleles = self.third_alleles.wrapping_add(1);
                if self.third_alleles < 100
                    && let (Some(site), Some((allele, read))) = (&self.current, &self.offender)
                {
                    self.log.debugLazy(|| {
                        format!(
                            "Skipping a locus due to third allele: {allele} but expected {} queryInterval {} offending read name is : {}",
                            list(site.alleles.as_deref()),
                            site.interval,
                            read.as_deref().unwrap_or("null")
                        )
                    });
                }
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
                self.log
                    .debug(["will not use this locus due to lack of evidence of het site."]);
            }
            if self.usable && self.new_locus {
                self.report.counts.merge(&self.locus);
                let sites = self.report.counts.sites;
                self.log
                    .debugLazy(|| format!("merging metric. total nSites so far: {sites}"));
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

    fn accept(
        &mut self,
        mut set: DuplicateSet,
        progress: &mut Result<ProgressLogger, JavaException>,
    ) -> NativeResult<bool> {
        let rep = set.getRepresentative().ok_or("empty duplicate set")?;
        let span = CollectIndependentReplicateMetrics::queryIntervalFromSamRecord(rep)?;
        let progress = progress.as_mut().map_err(|e| e.clone())?;
        progress.record(rep)?;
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
        self.log.debugLazy(|| format!("set size is: {size}"));
        self.log
            .debugLazy(|| format!("alleles in VC: {}", list(site.alleles.as_deref())));
        let reads = set.getRecords()?;
        let (mut reference, mut alt, mut other) = (0i32, 0i32, 0i32);
        for r in reads {
            let pos = r.getReadPositionAtReferencePosition(site.interval.start)?;
            if pos == 0 {
                self.log.debug(["got offset -1, getting new set"]);
                return Ok(true);
            }
            let offset = (pos - 1) as usize;
            let qual = r.tryGetBaseQualities()?.unwrap_or_default();
            let bases = r.tryGetReadBases()?.unwrap_or_default();
            let at = |values: &[u8]| {
                values.get(offset).copied().ok_or_else(|| {
                    exceptions::error(
                        "java.lang.ArrayIndexOutOfBoundsException",
                        format!("Index {offset} out of bounds for length {}", values.len()),
                    )
                })
            };
            if i32::from(at(qual)? as i8) <= self.options.bq.clone()? {
                self.log.debug(["got low read quality, getting new set"]);
                return Ok(true);
            }
            let allele = Allele::createAlternateByte(at(bases)?)?;
            let alleles = site.alleles.as_deref().ok_or_else(|| {
                exceptions::error(
                    "java.lang.NullPointerException",
                    r#"Cannot invoke "java.util.List.get(int)" because "allelesInVc" is null"#,
                )
            })?;
            let [a, b, ..] = alleles else {
                return Err("heterozygote without two alleles".into());
            };
            if a.basesMatchAllele(&allele) {
                reference = reference.wrapping_add(1);
            } else if b.basesMatchAllele(&allele) {
                alt = alt.wrapping_add(1);
            } else {
                other = other.wrapping_add(1);
                self.usable = false;
                self.offender = Some((allele, r.tryGetReadName()?.map(str::to_owned)));
            }
        }
        m.reference = m.reference.wrapping_add(reference);
        m.alternate = m.alternate.wrapping_add(alt);
        if size != 2 && size != 3 {
            return Ok(true);
        }
        let class = CollectIndependentReplicateMetrics::classifySet(reference, alt, other)?;
        self.log
            .debugLazy(|| format!("Classification of set is: {}", class.name()));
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
        let stop = self.options.stop.clone()?;
        Ok(stop <= 0 || progress.getCount() <= i64::from(stop))
    }

    fn double(&mut self, reads: &[SAMRecord], class: SetClassification) -> NativeResult<()> {
        let m = &mut self.locus;
        let mut good = true;
        for r in reads {
            let q = r
                .getStringAttribute(self.options.quality.clone()?)?
                .unwrap_or_default();
            let scores = SAMUtils::fastqToPhred(q)?.unwrap_or_default();
            if scores.is_empty() {
                continue;
            }
            let minimum = self.options.barcode_bq.clone()?;
            if scores.iter().any(|&s| i32::from(s) < minimum) {
                good = false;
                break;
            }
        }
        self.log.debugLazy(|| format!("using barcodes?{good}"));
        if good {
            m.good = m.good.wrapping_add(1);
        } else {
            m.bad = m.bad.wrapping_add(1);
        }
        let mut tags = Vec::new();
        for r in reads {
            tags.push(
                r.getStringAttribute(self.options.tag.clone()?)?
                    .unwrap_or_default(),
            );
        }
        self.log
            .debugLazy(|| format!("found UMIs:{}", list(Some(&tags))));
        let (a, b) = (tags[0], tags[1]);
        let mut orientation = [false; 2];
        for (i, r) in reads.iter().enumerate() {
            orientation[i] = !r.getReadPairedFlag() || r.getFirstOfPairFlag()?;
        }
        let contra = orientation[0] != orientation[1];
        self.log
            .debugLazy(|| format!("reads have multiple orientation?{contra}"));
        let distance = CollectIndependentReplicateMetrics::calculateEditDistance(a, b)?;
        self.log
            .debugLazy(|| format!("Edit distance between umi: {distance}"));
        if good && distance != 0 {
            if contra {
                m.contra = m.contra.wrapping_add(1);
            } else {
                m.co = m.co.wrapping_add(1);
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
