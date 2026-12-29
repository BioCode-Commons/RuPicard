//! Port of `picard/analysis/directed/RnaSeqMetricsCollector.java` (owner: T29).
#![allow(non_snake_case)]
use crate::helpers::exceptions::{
    Outcome, class_of, error, illegal_argument, library_error, record_error,
};
use crate::helpers::jvm_heap;
use crate::picard::annotation::locus_function::LocusFunction;
use crate::picard::util::sequence_dictionary_utils::SequenceDictionaryUtils;
use crate::picard::{
    analysis::{
        metric_accumulation_level::MetricAccumulationLevel, rna_seq_metrics::RnaSeqMetrics,
    },
    annotation::{
        gene::{GeneTranscript, PicardGene},
        ref_flat_reader::GeneDetector,
    },
    metrics::{
        multi_level_collector::{ChildRef, CollectorFactory, MultiLevelCollector},
        multilevel_metrics::MetricBean,
        per_unit_metric_collector::PerUnitMetricCollector,
        sam_record_and_reference::{RecordRef, ReferenceRef},
        sam_record_multi_level_collector::SAMRecordMultiLevelCollector,
    },
    util::{graph_utils::map_order, math_util},
};
use ruhtsjdk::htsjdk::samtools::{
    PairOrientation, SAMRecord, SAMUtils, SamPairUtil,
    util::{Interval, OverlapDetector},
};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMReadGroupRecord,
    metrics::MetricsFile,
    util::{Histogram, IOUtil, IntervalList, Log, SequenceUtil},
};
use rupicard_jdk::java::{
    lang::{j_str::JStr, throwable::JavaException},
    util::arrays,
};
use std::collections::{BTreeMap, BTreeSet};
use std::{cell::RefCell, path::Path, rc::Rc};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[allow(non_camel_case_types, clippy::upper_case_acronyms)]
pub enum StrandSpecificity {
    NONE,
    FIRST_READ_TRANSCRIPTION_STRAND,
    SECOND_READ_TRANSCRIPTION_STRAND,
}
impl StrandSpecificity {
    pub fn valueOf(value: &str) -> Outcome<Self> {
        match value {
            "NONE" => Ok(Self::NONE),
            "FIRST_READ_TRANSCRIPTION_STRAND" => Ok(Self::FIRST_READ_TRANSCRIPTION_STRAND),
            "SECOND_READ_TRANSCRIPTION_STRAND" => Ok(Self::SECOND_READ_TRANSCRIPTION_STRAND),
            _ => Err(illegal_argument(format!(
                "No enum constant picard.analysis.directed.RnaSeqMetricsCollector.StrandSpecificity.{value}"
            )).into()),
        }
    }
}

pub struct RnaSeqMetricsCollector {
    pub levels: MultiLevelCollector<RnaSeqFactory>,
    batch: std::cell::OnceCell<Option<(Arc<Annotation>, Transcripts)>>,
}
pub struct RnaSeqFactory(Rc<RnaSeqOptions>);
pub struct RnaSeqOptions {
    minimumLength: i32,
    strandSpecificity: StrandSpecificity,
    rrnaFragmentPercentage: f64,
    ribosomalInitialValue: Option<i64>,
    endBiasBases: i32,
    ignoredSequenceIndices: BTreeSet<i32>,
    geneOverlapDetector: GeneDetector,
    ribosomalSequenceOverlapDetector: OverlapDetector<Interval>,
    collectCoverageStatistics: bool,
}
impl RnaSeqMetricsCollector {
    #[allow(non_upper_case_globals)]
    pub const defaultEndBiasBases: i32 = 100;
    #[allow(clippy::too_many_arguments)]
    pub fn newWithEndBiasBases(
        accumulationLevels: &[MetricAccumulationLevel],
        samRgRecords: &[SAMReadGroupRecord],
        ribosomalBasesInitialValue: Option<i64>,
        geneOverlapDetector: GeneDetector,
        ribosomalSequenceOverlapDetector: OverlapDetector<Interval>,
        ignoredSequenceIndices: BTreeSet<i32>,
        minimumLength: i32,
        strandSpecificity: StrandSpecificity,
        rrnaFragmentPercentage: f64,
        collectCoverageStatistics: bool,
        endBiasBases: i32,
    ) -> Outcome<Self> {
        let options = Rc::new(RnaSeqOptions {
            minimumLength,
            strandSpecificity,
            rrnaFragmentPercentage,
            ribosomalInitialValue: ribosomalBasesInitialValue,
            endBiasBases,
            ignoredSequenceIndices,
            geneOverlapDetector,
            ribosomalSequenceOverlapDetector,
            collectCoverageStatistics,
        });
        let mut levels = MultiLevelCollector::new(RnaSeqFactory(options));
        let groups = samRgRecords.iter().cloned().map(Some).collect::<Vec<_>>();
        levels.setup(Some(accumulationLevels), Some(&groups))?;
        Ok(Self {
            levels,
            batch: Default::default(),
        })
    }
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        accumulationLevels: &[MetricAccumulationLevel],
        samRgRecords: &[SAMReadGroupRecord],
        ribosomalBasesInitialValue: Option<i64>,
        geneOverlapDetector: GeneDetector,
        ribosomalSequenceOverlapDetector: OverlapDetector<Interval>,
        ignoredSequenceIndices: BTreeSet<i32>,
        minimumLength: i32,
        strandSpecificity: StrandSpecificity,
        rrnaFragmentPercentage: f64,
        collectCoverageStatistics: bool,
    ) -> Outcome<Self> {
        Self::newWithEndBiasBases(
            accumulationLevels,
            samRgRecords,
            ribosomalBasesInitialValue,
            geneOverlapDetector,
            ribosomalSequenceOverlapDetector,
            ignoredSequenceIndices,
            minimumLength,
            strandSpecificity,
            rrnaFragmentPercentage,
            collectCoverageStatistics,
            Self::defaultEndBiasBases,
        )
    }
    pub fn makeChildCollector(
        options: &Rc<RnaSeqOptions>,
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
    ) -> PerUnitRnaSeqMetricsCollector {
        PerUnitRnaSeqMetricsCollector::new(
            options.clone(),
            sample,
            library,
            readGroup,
            options.ribosomalInitialValue,
        )
    }
    pub fn makeOverlapDetector(
        samFile: &Path,
        header: &SAMFileHeader,
        ribosomalIntervalsFile: Option<&Path>,
        log: &Log,
    ) -> Outcome<OverlapDetector<Interval>> {
        let Some(path) = ribosomalIntervalsFile else {
            return Ok(OverlapDetector::new(0, 0));
        };
        let list = IntervalList::fromFile(path).map_err(|e| {
            let class = class_of(&e).unwrap_or("htsjdk.samtools.SAMException");
            error(class, e.to_string())
        })?;
        let absolute = |p: &Path| IOUtil::absolutePath(p).unwrap_or_else(|_| p.to_owned());
        if list.size() == 0 {
            log.warn([format!(
                "The RIBOSOMAL_INTERVALS file, {} does not contain intervals",
                absolute(path).display()
            )]);
        }
        SequenceUtil::assertSequenceDictionariesEqual(
            header.getSequenceDictionary(),
            list.getHeader().getSequenceDictionary(),
        )
        .map_err(|e| {
            let message = format!(
                "Sequence dictionaries differ in {} and {}",
                absolute(samFile).display(),
                absolute(path).display()
            );
            SequenceDictionaryUtils::differ(message, e)
        })?;
        let unique = list.uniqued().map_err(illegal_argument)?;
        Ok(OverlapDetector::create(unique.getIntervals()).map_err(illegal_argument)?)
    }
    pub fn makeIgnoredSequenceIndicesSet(
        header: &SAMFileHeader,
        ignoredSequence: &[String],
    ) -> Outcome<BTreeSet<i32>> {
        let mut ignored = BTreeSet::new();
        for name in ignoredSequence {
            let index = header
                .getSequenceDictionary()
                .getSequenceIndex(name.as_str());
            if index < 0 {
                return Err(error(
                    "picard.PicardException",
                    format!("Unrecognized sequence {name} passed as argument to IGNORE_SEQUENCE"),
                )
                .into());
            }
            ignored.insert(index);
        }
        Ok(ignored)
    }
}
impl CollectorFactory for RnaSeqFactory {
    type Arg = Option<RecordRef>;
    type Child = PerUnitRnaSeqMetricsCollector;
    fn makeArg(
        &mut self,
        record: Option<RecordRef>,
        reference: Option<ReferenceRef>,
    ) -> Outcome<Self::Arg> {
        Ok(SAMRecordMultiLevelCollector::makeArg(record, reference))
    }
    fn makeChildCollector(
        &mut self,
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
    ) -> Outcome<Option<ChildRef<Self::Child>>> {
        Ok(Some(Rc::new(RefCell::new(
            RnaSeqMetricsCollector::makeChildCollector(&self.0, sample, library, readGroup),
        ))))
    }
}

// Gene.Transcript.equals deliberately omits the gene, exon bounds and strand.
// Keep the original key object and the first allocated coverage array on a hit.
type TxKey = (Option<JStr>, i32, i32, i32, i32);
fn key(tx: &GeneTranscript) -> TxKey {
    (
        tx.name.clone(),
        tx.transcriptionStart,
        tx.transcriptionEnd,
        tx.codingStart,
        tx.codingEnd,
    )
}
fn gene_key(g: &PicardGene) -> (Option<JStr>, i32, i32, bool) {
    (
        g.getContig().cloned(),
        g.getStart(),
        g.getEnd(),
        g.isNegativeStrand(),
    )
}
/// Picard counts the coverage of a transcript in an `int[]`.
fn coverage_size(tx: &GeneTranscript) -> Outcome<usize> {
    jvm_heap::array_length(tx.length(), size_of::<i32>()).map_err(Into::into)
}
#[derive(Default)]
pub struct TranscriptCoverage {
    slots: BTreeMap<TxKey, usize>,
    entries: Vec<(GeneTranscript, Vec<i32>)>,
}
impl TranscriptCoverage {
    fn counts(&mut self, tx: &GeneTranscript) -> Outcome<&mut [i32]> {
        let next = self.entries.len();
        let index = *self.slots.entry(key(tx)).or_insert(next);
        if index == next {
            tx.hashCode()?;
            let size = coverage_size(tx)?;
            self.entries.push((tx.clone(), vec![0; size]));
        }
        Ok(&mut self.entries[index].1)
    }
}
pub struct PerUnitRnaSeqMetricsCollector {
    pub metrics: RnaSeqMetrics,
    options: Rc<RnaSeqOptions>,
    coverageByTranscript: TranscriptCoverage,
}
impl PerUnitRnaSeqMetricsCollector {
    pub fn newWithMetrics(
        options: Rc<RnaSeqOptions>,
        mut metrics: RnaSeqMetrics,
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
        ribosomalBasesInitialValue: Option<i64>,
    ) -> Self {
        metrics.SAMPLE = sample.map(str::to_owned);
        metrics.LIBRARY = library.map(str::to_owned);
        metrics.READ_GROUP = readGroup.map(str::to_owned);
        metrics.RIBOSOMAL_BASES = ribosomalBasesInitialValue;
        Self {
            metrics,
            options,
            coverageByTranscript: TranscriptCoverage::default(),
        }
    }
    pub fn new(
        options: Rc<RnaSeqOptions>,
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
        ribosomalBasesInitialValue: Option<i64>,
    ) -> Self {
        Self::newWithMetrics(
            options,
            RnaSeqMetrics::new(),
            sample,
            library,
            readGroup,
            ribosomalBasesInitialValue,
        )
    }
    pub fn getNumAlignedBases(rec: &SAMRecord) -> Outcome<i32> {
        Ok(rec
            .getAlignmentBlocks()
            .map_err(record_error)?
            .iter()
            .fold(0i32, |n, b| n.wrapping_add(b.getLength())))
    }
    fn copyAndReverse(input: &[f64]) -> Vec<f64> {
        input.iter().rev().copied().collect()
    }
    pub fn getGenesForPickTranscripts(&self) -> Vec<PicardGene> {
        self.options.geneOverlapDetector.getAll()
    }
    fn getGenesWithTranscripts(&self, coverage: &TranscriptCoverage) -> Outcome<Vec<PicardGene>> {
        let all: BTreeSet<_> = self
            .getGenesForPickTranscripts()
            .iter()
            .map(gene_key)
            .collect();
        let order = coverage
            .entries
            .iter()
            .map(|(tx, _)| tx.hashCode())
            .collect::<Result<Vec<_>, JavaException>>()?;
        let mut seen = BTreeSet::new();
        let mut genes = Vec::new();
        for i in map_order(&order) {
            let gene = coverage.entries[i].0.getGene();
            let k = gene_key(&gene);
            if all.contains(&k) && seen.insert(k) {
                genes.push(gene)
            }
        }
        let hashes = genes
            .iter()
            .map(|g| g.hashCode())
            .collect::<Result<Vec<_>, JavaException>>()?;
        Ok(map_order(&hashes)
            .into_iter()
            .map(|i| genes[i].clone())
            .collect())
    }
    pub fn pickTranscripts<'a>(
        &self,
        transcriptCoverage: &'a TranscriptCoverage,
    ) -> Outcome<Vec<(GeneTranscript, &'a [i32])>> {
        let mut best = Vec::new();
        let mut slots = BTreeMap::new();
        let mut hashes = Vec::new();
        for gene in self.getGenesWithTranscripts(transcriptCoverage)? {
            let mut selected = None;
            let mut bestMean = 0.0;
            for tx in gene.iterator() {
                let tx = tx?;
                if tx.length() < self.options.minimumLength.max(self.options.endBiasBases) {
                    continue;
                }
                let index = *transcriptCoverage.slots.get(&key(&tx)).ok_or_else(|| {
                    error(
                        "java.lang.NullPointerException",
                        r#"Cannot read the array length because "cov" is null"#,
                    )
                })?;
                let counts = &transcriptCoverage.entries[index].1;
                let values = math_util::promote(counts.as_slice())?;
                let mean = math_util::mean_range(values.as_slice(), 0, counts.len() as i32)?;
                if mean < 1.0 {
                    continue;
                }
                if selected.is_none() || mean > bestMean {
                    selected = Some((tx, index));
                    bestMean = mean
                }
            }
            if let Some((tx, index)) = selected {
                let pos = *slots.entry(key(&tx)).or_insert(best.len());
                if pos == best.len() {
                    hashes.push(tx.hashCode()?);
                    best.push((tx, index, bestMean))
                } else {
                    best[pos].2 = bestMean
                }
            }
        }
        let mut means: Vec<_> = best.iter().map(|x| x.2).collect();
        arrays::sort_f64(&mut means);
        // Picard's threshold really is size - 1001, including ties.
        let minimum = means
            .get(means.len().saturating_sub(1001))
            .copied()
            .unwrap_or(0.0);
        let order: Vec<_> = map_order(&hashes)
            .into_iter()
            .filter(|&i| best[i].2 >= minimum)
            .collect();
        let filtered: Vec<_> = order.iter().map(|&i| hashes[i]).collect();
        Ok(map_order(&filtered)
            .into_iter()
            .map(|k| {
                let (tx, index, _) = &best[order[k]];
                (tx.clone(), transcriptCoverage.entries[*index].1.as_slice())
            })
            .collect())
    }
    fn computeCoverageMetrics(&mut self) -> Outcome<Histogram<i32>> {
        let mut cvs = Histogram::<f64>::new();
        let mut five = Histogram::<f64>::new();
        let mut three = Histogram::<f64>::new();
        let mut ratios = Histogram::<f64>::new();
        let prefix = self
            .metrics
            .READ_GROUP
            .as_deref()
            .or(self.metrics.LIBRARY.as_deref())
            .or(self.metrics.SAMPLE.as_deref())
            .unwrap_or("All_Reads");
        let mut normalized = Histogram::withLabels(
            "normalized_position",
            format!("{prefix}.normalized_coverage"),
        );
        let transcripts = self.pickTranscripts(&self.coverageByTranscript)?;
        let count = transcripts.len() as f64;
        for (tx, counts) in transcripts {
            let values = math_util::promote(counts)?;
            let cov = if tx.getGene().isPositiveStrand() {
                values
            } else {
                Self::copyAndReverse(&values)
            };
            let mean = math_util::mean(cov.as_slice())?;
            let stdev = math_util::stddev(cov.as_slice(), mean)?;
            cvs.increment(stdev / mean);
            let n = self.options.endBiasBases;
            let left = math_util::mean_range(cov.as_slice(), 0, n)?;
            let right = math_util::mean_range(
                cov.as_slice(),
                (cov.len() as i32).wrapping_sub(n),
                cov.len() as i32,
            )?;
            five.increment(left / mean);
            three.increment(right / mean);
            ratios.increment(math_util::divide(left, right));
            let last = cov.len() as i32 - 1;
            for percent in 0..=100 {
                let p = f64::from(percent) / 100.;
                let start = (0f64.max(f64::from(last) * (p - 0.005))) as i32;
                let end = f64::from(last).min(f64::from(last) * (p + 0.005)) as i32;
                let mut sum = 0.;
                for i in start..=end {
                    sum += cov[i as usize]
                }
                normalized
                    .incrementBy(percent, ((sum / f64::from(end - start + 1)) / mean) / count);
            }
        }
        self.metrics.MEDIAN_CV_COVERAGE = cvs.getMedian().map_err(illegal_argument)?;
        self.metrics.MEDIAN_5PRIME_BIAS = five.getMedian().map_err(illegal_argument)?;
        self.metrics.MEDIAN_3PRIME_BIAS = three.getMedian().map_err(illegal_argument)?;
        self.metrics.MEDIAN_5PRIME_TO_3PRIME_BIAS = ratios.getMedian().map_err(illegal_argument)?;
        Ok(normalized)
    }
}
impl PerUnitRnaSeqMetricsCollector {
    // Equivalence: EQP-TRANSCRIPTS
    pub(crate) fn accept_read(&mut self, rec: &SAMRecord) -> Outcome<()> {
        let options = &self.options;
        Self::classify(
            rec,
            &mut self.metrics,
            &options.ignoredSequenceIndices,
            options.strandSpecificity,
            options.rrnaFragmentPercentage,
            |interval| {
                let mut intersection = 0;

                for overlapping in options
                    .ribosomalSequenceOverlapDetector
                    .getOverlaps(interval)
                {
                    intersection = intersection.max(
                        overlapping
                            .getIntersectionLength(interval)
                            .map_err(illegal_argument)?,
                    )
                }
                Ok(intersection)
            },
            |name, start, end| {
                options
                    .geneOverlapDetector
                    .getOverlaps(&JStr::from(name), start, end)
            },
            |genes, pos, len, functions| {
                for gene in genes {
                    for tx in gene.iterator() {
                        let tx = tx?;
                        tx.assignLocusFunctionForRange(pos, Some(functions))?;
                        if options.collectCoverageStatistics {
                            let counts = self.coverageByTranscript.counts(&tx)?;
                            tx.addCoverageCounts(
                                pos,
                                pos.wrapping_add(len).wrapping_sub(1),
                                Some(counts),
                            )?;
                        }
                    }
                }
                Ok(())
            },
            |gene| (gene.getStart(), gene.getEnd(), gene.isNegativeStrand()),
        )
    }

    // Equivalence: EQP-METRIC-BATCHES
    #[allow(clippy::too_many_arguments)]
    fn classify<G>(
        rec: &SAMRecord,
        metrics: &mut RnaSeqMetrics,
        ignored: &BTreeSet<i32>,
        specificity: StrandSpecificity,
        threshold: f64,
        intersection: impl FnOnce(&Interval) -> Outcome<i32>,
        find: impl FnOnce(&str, i32, i32) -> Vec<G>,
        mut annotate: impl FnMut(&[G], i32, i32, &mut [Option<LocusFunction>]) -> Outcome<()>,
        span: impl FnOnce(&G) -> (i32, i32, bool),
    ) -> Outcome<()> {
        if rec.getReadFailsVendorQualityCheckFlag() {
            return Ok(());
        }
        if !rec.isSecondaryAlignment() {
            metrics.PF_BASES = metrics
                .PF_BASES
                .wrapping_add(i64::from(rec.getReadLength()))
        }
        if rec.isSecondaryAlignment() || rec.getReadUnmappedFlag() {
            return Ok(());
        }
        let index = rec.getReferenceIndex().map_err(record_error)?;
        if ignored.contains(&index) {
            metrics.IGNORED_READS = metrics.IGNORED_READS.wrapping_add(1);
            return Ok(());
        }
        let start = rec.getAlignmentStart();
        let end = rec.getAlignmentEnd().map_err(record_error)?;
        let paired = rec.getReadPairedFlag();
        let mateUnmapped = paired && rec.getMateUnmappedFlag().map_err(record_error)?;
        let fragment = if !paired {
            Some((start, end))
        } else if mateUnmapped || index != rec.getMateReferenceIndex().map_err(record_error)? {
            None
        } else {
            let lo = start.min(rec.getMateAlignmentStart());
            Some((
                lo,
                lo.wrapping_add(rec.getInferredInsertSize().wrapping_abs())
                    .wrapping_sub(1),
            ))
        };
        if let Some((left, right)) = fragment {
            let interval = Interval::new(rec.getReferenceName(), left, right);
            let intersection = intersection(&interval)?;
            if f64::from(intersection) / f64::from(interval.length()) >= threshold {
                let r=metrics.RIBOSOMAL_BASES.as_mut().ok_or_else(||error("java.lang.NullPointerException",r#"Cannot invoke "java.lang.Long.longValue()" because "this.metrics.RIBOSOMAL_BASES" is null"#))?;
                let aligned = i64::from(Self::getNumAlignedBases(rec)?);
                *r = r.wrapping_add(aligned);
                metrics.PF_ALIGNED_BASES = metrics.PF_ALIGNED_BASES.wrapping_add(aligned);
                return Ok(());
            }
        }
        let genes = find(rec.getReferenceName(), start, end);
        let mut overlapsExon = false;
        for block in rec.getAlignmentBlocks().map_err(record_error)? {
            let pos = block.getReferenceStart();
            let len = block.getLength();
            // Picard makes an array with a reference of at least four bytes for each base.
            let size = jvm_heap::array_length(len, 4)?;
            // With no transcripts the whole block retains its initial label.
            // See EQP-TRANSCRIPTS.
            if genes.is_empty() {
                metrics.PF_ALIGNED_BASES = metrics.PF_ALIGNED_BASES.wrapping_add(i64::from(len));
                metrics.INTERGENIC_BASES = metrics.INTERGENIC_BASES.wrapping_add(i64::from(len));
                continue;
            }
            let mut functions = vec![Some(LocusFunction::Intergenic); size];
            annotate(&genes, pos, len, &mut functions)?;
            for function in functions.into_iter().flatten() {
                metrics.PF_ALIGNED_BASES = metrics.PF_ALIGNED_BASES.wrapping_add(1);
                let counter = match function {
                    LocusFunction::Intergenic => &mut metrics.INTERGENIC_BASES,
                    LocusFunction::Intronic => &mut metrics.INTRONIC_BASES,
                    LocusFunction::Utr => {
                        overlapsExon = true;
                        &mut metrics.UTR_BASES
                    }
                    LocusFunction::Coding => {
                        overlapsExon = true;
                        &mut metrics.CODING_BASES
                    }
                    LocusFunction::Ribosomal => {
                        metrics.RIBOSOMAL_BASES.as_mut().ok_or_else(|| {
                            error("java.lang.NullPointerException", "RIBOSOMAL_BASES is null")
                        })?
                    }
                };
                *counter = counter.wrapping_add(1);
            }
        }
        if !rec.getSupplementaryAlignmentFlag() && overlapsExon && genes.len() == 1 {
            let (lo, hi, negative) = span(&genes[0]);
            let agrees = rec.getReadNegativeStrandFlag() == negative;
            let first = !paired || rec.getFirstOfPairFlag().map_err(record_error)?;
            if specificity != StrandSpecificity::NONE {
                let firstAgrees = specificity == StrandSpecificity::FIRST_READ_TRANSCRIPTION_STRAND;
                let counter = if agrees == (first == firstAgrees) {
                    &mut metrics.CORRECT_STRAND_READS
                } else {
                    &mut metrics.INCORRECT_STRAND_READS
                };
                *counter = counter.wrapping_add(1)
            }
            if first {
                let (proper, left, right) = if !paired {
                    (true, start, end)
                } else if mateUnmapped {
                    (false, 0, 0)
                } else {
                    let cigar = SAMUtils::getMateCigar(rec).map_err(library_error)?;
                    let length = cigar.map_or(rec.getReadLength(), |c| c.getReferenceLength());
                    let mateStart = rec.getMateAlignmentStart();
                    let fr = rec.getReferenceName() == rec.getMateReferenceName()
                        && SamPairUtil::getPairOrientation(rec).map_err(library_error)?
                            == PairOrientation::FR;
                    (
                        fr,
                        start.min(mateStart),
                        end.max(mateStart.wrapping_add(length).wrapping_sub(1)),
                    )
                };
                let counter = if !proper || left < lo || right > hi {
                    &mut metrics.NUM_UNEXPLAINED_READS
                } else if agrees {
                    &mut metrics.NUM_R1_TRANSCRIPT_STRAND_READS
                } else {
                    &mut metrics.NUM_R2_TRANSCRIPT_STRAND_READS
                };
                *counter = counter.wrapping_add(1)
            }
        }
        Ok(())
    }
}
use crate::helpers::metric_batches::{Routed, Spans};
use crate::picard::{annotation::gene::Loci, cmdline::command_line_program::NativeResult};
use std::sync::Arc;

pub(crate) struct Annotation {
    genes: Spans,
    intervals: Vec<Interval>,
    loci: Vec<Vec<Loci<'static>>>,
    ribosomes: Spans,
    rrna: Vec<Interval>,
    ignored: BTreeSet<i32>,
    specificity: StrandSpecificity,
    threshold: f64,
    initial: Option<i64>,
}

#[derive(Default)]
pub(crate) struct RnaCounts {
    metrics: RnaSeqMetrics,
    blocks: Vec<CoveredBlock>,
}

struct CoveredBlock {
    first: usize,
    // With several genes the original detector supplies their order.
    query: Option<(i32, i32)>,
    pos: i32,
    end: i32,
}

type Transcripts = Vec<Vec<GeneTranscript>>;
impl RnaSeqMetricsCollector {
    // Equivalence: EQP-METRIC-BATCHES
    /// Check before the first read that deferred coverage cannot fail.
    /// Equal keys may have different exon arrays, so retain the serial
    /// loop for them. Keep the original gene objects on the caller.
    pub(crate) fn annotation(&self) -> Option<&Arc<Annotation>> {
        self.batch
            .get_or_init(|| self.snapshot())
            .as_ref()
            .map(|(a, _)| a)
    }
    // Equivalence: EQP-METRIC-BATCHES
    fn snapshot(&self) -> Option<(Arc<Annotation>, Transcripts)> {
        let o = &self.levels.factory.0;
        let mut intervals = Vec::new();
        let mut transcripts = Vec::new();
        let mut loci = Vec::new();
        let mut seen = BTreeSet::new();
        for gene in o.geneOverlapDetector.getAll() {
            let name = gene.getContig()?.to_string_lossy();
            intervals.push(Interval::withStrandAndName(
                name.as_str(),
                gene.getStart(),
                gene.getEnd(),
                gene.isNegativeStrand(),
                None,
            ));
            let txs = gene
                .iterator()
                .collect::<Result<Vec<_>, JavaException>>()
                .ok()?;
            if txs.is_empty() {
                return None;
            }
            for tx in &txs {
                let mut length = 0i64;
                let mut last = None;
                for exon in tx.exons() {
                    let e = exon?;
                    if e.start > e.end || last.is_some_and(|end| end >= e.start) {
                        return None;
                    }
                    length += i64::from(e.end) - i64::from(e.start) + 1;
                    last = Some(e.end);
                }
                if tx.name.is_none() || length != i64::from(tx.length()) || !seen.insert(key(tx)) {
                    return None;
                }
                coverage_size(tx).ok()?;
            }
            loci.push(txs.iter().map(GeneTranscript::snapshot).collect());
            transcripts.push(txs);
        }
        let rrna: Vec<_> = o
            .ribosomalSequenceOverlapDetector
            .getAll()
            .into_iter()
            .collect();
        Some((
            Arc::new(Annotation {
                genes: Spans::new(&intervals, 0),
                intervals,
                loci,
                ribosomes: Spans::new(&rrna, 0),
                rrna,
                ignored: o.ignoredSequenceIndices.clone(),
                specificity: o.strandSpecificity,
                threshold: o.rrnaFragmentPercentage,
                initial: o.ribosomalInitialValue,
            }),
            transcripts,
        ))
    }

    // Equivalence: EQP-METRIC-BATCHES
    pub(crate) fn merge(&mut self, rows: Routed<RnaCounts>) -> NativeResult<()> {
        let (_, txs) = self
            .batch
            .get()
            .and_then(Option::as_ref)
            .expect("prepared annotation");
        for (group, count) in rows.iter() {
            self.levels.accept_group(group, |unit| {
                let m = &mut unit.metrics;
                let c = &count.metrics;
                m.PF_BASES = m.PF_BASES.wrapping_add(c.PF_BASES);
                m.PF_ALIGNED_BASES = m.PF_ALIGNED_BASES.wrapping_add(c.PF_ALIGNED_BASES);
                m.CODING_BASES = m.CODING_BASES.wrapping_add(c.CODING_BASES);
                m.UTR_BASES = m.UTR_BASES.wrapping_add(c.UTR_BASES);
                m.INTRONIC_BASES = m.INTRONIC_BASES.wrapping_add(c.INTRONIC_BASES);
                m.INTERGENIC_BASES = m.INTERGENIC_BASES.wrapping_add(c.INTERGENIC_BASES);
                m.IGNORED_READS = m.IGNORED_READS.wrapping_add(c.IGNORED_READS);
                m.CORRECT_STRAND_READS =
                    m.CORRECT_STRAND_READS.wrapping_add(c.CORRECT_STRAND_READS);
                m.INCORRECT_STRAND_READS = m
                    .INCORRECT_STRAND_READS
                    .wrapping_add(c.INCORRECT_STRAND_READS);
                m.NUM_R1_TRANSCRIPT_STRAND_READS = m
                    .NUM_R1_TRANSCRIPT_STRAND_READS
                    .wrapping_add(c.NUM_R1_TRANSCRIPT_STRAND_READS);
                m.NUM_R2_TRANSCRIPT_STRAND_READS = m
                    .NUM_R2_TRANSCRIPT_STRAND_READS
                    .wrapping_add(c.NUM_R2_TRANSCRIPT_STRAND_READS);
                m.NUM_UNEXPLAINED_READS = m
                    .NUM_UNEXPLAINED_READS
                    .wrapping_add(c.NUM_UNEXPLAINED_READS);
                if let (Some(r), Some(n)) = (&mut m.RIBOSOMAL_BASES, c.RIBOSOMAL_BASES) {
                    *r = r.wrapping_add(n);
                }
                for b in &count.blocks {
                    let mut cover = |tx: &GeneTranscript| -> Outcome {
                        let counts = unit.coverageByTranscript.counts(tx)?;
                        Ok(tx.addCoverageCounts(b.pos, b.end, Some(counts))?)
                    };
                    if let Some((start, end)) = b.query {
                        let seq = txs[b.first]
                            .first()
                            .expect("gene with transcripts")
                            .getGene();
                        for gene in unit.options.geneOverlapDetector.getOverlaps(
                            seq.getContig().expect("contig"),
                            start,
                            end,
                        ) {
                            for tx in gene.iterator() {
                                cover(&tx?)?;
                            }
                        }
                    } else {
                        for tx in &txs[b.first] {
                            cover(tx)?;
                        }
                    }
                }
                Ok(())
            })?;
        }
        Ok(())
    }
}

impl Annotation {
    // Equivalence: EQP-METRIC-BATCHES
    pub(crate) fn count(&self, rows: &mut Routed<RnaCounts>, rec: &SAMRecord) -> NativeResult<()> {
        let c = rows.consecutive(rec, || {
            let mut row = RnaCounts::default();
            row.metrics.RIBOSOMAL_BASES = self.initial.map(|_| 0);
            row
        })?;
        PerUnitRnaSeqMetricsCollector::classify(
            rec,
            &mut c.metrics,
            &self.ignored,
            self.specificity,
            self.threshold,
            |interval| {
                let mut intersection = 0;
                for i in self.ribosomes.overlaps(
                    rec.getReferenceName(),
                    interval.getStart(),
                    interval.getEnd(),
                ) {
                    intersection = intersection.max(
                        self.rrna[i]
                            .getIntersectionLength(interval)
                            .map_err(illegal_argument)?,
                    );
                }
                Ok(intersection)
            },
            |name, start, end| self.genes.overlaps(name, start, end).collect(),
            |genes, pos, len, functions| {
                for &i in genes {
                    for tx in &self.loci[i] {
                        tx.assign(pos, Some(functions))?;
                    }
                }
                if let Some(&first) = genes.first() {
                    let query = if genes.len() > 1 {
                        Some((
                            rec.getAlignmentStart(),
                            rec.getAlignmentEnd().map_err(record_error)?,
                        ))
                    } else {
                        None
                    };
                    c.blocks.push(CoveredBlock {
                        first,
                        query,
                        pos,
                        end: pos.wrapping_add(len).wrapping_sub(1),
                    });
                }
                Ok(())
            },
            |&i| {
                let g = &self.intervals[i];
                (g.getStart(), g.getEnd(), g.isNegativeStrand())
            },
        )?;
        Ok(())
    }
}
impl PerUnitMetricCollector<Option<RecordRef>> for PerUnitRnaSeqMetricsCollector {
    type File = MetricsFile<i32>;
    fn acceptRecord(&mut self, args: &Option<RecordRef>) -> Outcome<()> {
        let rec=args.as_ref().ok_or_else(||error("java.lang.NullPointerException",r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadFailsVendorQualityCheckFlag()" because "rec" is null"#))?.borrow();
        self.accept_read(&rec)
    }
    fn finish(&mut self) -> Outcome<()> {
        let m = &mut self.metrics;
        if m.PF_ALIGNED_BASES > 0 {
            let aligned = m.PF_ALIGNED_BASES as f64;
            if let Some(r) = m.RIBOSOMAL_BASES {
                m.PCT_RIBOSOMAL_BASES = Some(r as f64 / aligned)
            }
            m.PCT_CODING_BASES = m.CODING_BASES as f64 / aligned;
            m.PCT_UTR_BASES = m.UTR_BASES as f64 / aligned;
            m.PCT_INTRONIC_BASES = m.INTRONIC_BASES as f64 / aligned;
            m.PCT_INTERGENIC_BASES = m.INTERGENIC_BASES as f64 / aligned;
            m.PCT_MRNA_BASES = m.PCT_CODING_BASES + m.PCT_UTR_BASES;
            m.PCT_USABLE_BASES =
                m.CODING_BASES.wrapping_add(m.UTR_BASES) as f64 / m.PF_BASES as f64;
        }
        if m.CORRECT_STRAND_READS > 0 || m.INCORRECT_STRAND_READS > 0 {
            m.PCT_CORRECT_STRAND_READS = m.CORRECT_STRAND_READS as f64
                / m.CORRECT_STRAND_READS
                    .wrapping_add(m.INCORRECT_STRAND_READS) as f64;
        }
        let examined = m
            .NUM_R1_TRANSCRIPT_STRAND_READS
            .wrapping_add(m.NUM_R2_TRANSCRIPT_STRAND_READS);
        if examined > 0 {
            m.PCT_R1_TRANSCRIPT_STRAND_READS =
                m.NUM_R1_TRANSCRIPT_STRAND_READS as f64 / examined as f64;
            m.PCT_R2_TRANSCRIPT_STRAND_READS =
                m.NUM_R2_TRANSCRIPT_STRAND_READS as f64 / examined as f64
        }
        Ok(())
    }
    fn addMetricsToFile(&mut self, file: Option<&mut Self::File>) -> Outcome<()> {
        let hist = self.computeCoverageMetrics()?;
        let file=file.ok_or_else(||error("java.lang.NullPointerException",r#"Cannot invoke "htsjdk.samtools.metrics.MetricsFile.addMetric(htsjdk.samtools.metrics.MetricBase)" because "file" is null"#))?;
        file.addMetric(self.metrics.to_metric_base());
        file.addHistogram(hist);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::picard::annotation::ref_flat_reader::RefFlatReader;
    use ruhtsjdk::htsjdk::samtools::SAMSequenceRecord;

    const TOO_LONG: &str = "java.lang.OutOfMemoryError: Requested array size exceeds VM limit";

    fn collector(name: &str, transcript: i32) -> RnaSeqMetricsCollector {
        let path = std::env::temp_dir().join(format!("{name}-{}.txt", std::process::id()));
        let row = format!("G\tT\tc\t+\t0\t{transcript}\t0\t{transcript}\t1\t0,\t{transcript},\n");
        std::fs::write(&path, row).unwrap();
        let genes = RefFlatReader::load(Some(&path), Some(&["c".into()]));
        std::fs::remove_file(&path).unwrap();
        RnaSeqMetricsCollector::new(
            &[MetricAccumulationLevel::ALL_READS],
            &[],
            None,
            genes.unwrap(),
            OverlapDetector::new(0, 0),
            BTreeSet::new(),
            500,
            StrandSpecificity::NONE,
            0.8,
            true,
        )
        .unwrap()
    }

    fn read(start: i32, bases: i32) -> SAMRecord {
        let mut header = SAMFileHeader::new();
        let contig = SAMSequenceRecord::new("c", i32::MAX).unwrap();
        header.addSequence(contig).unwrap();
        let mut read = SAMRecord::new(Some(header.into()));
        read.setReferenceName("c").unwrap();
        read.setAlignmentStart(start);
        read.setCigarString(format!("{bases}M").as_str());
        read
    }

    fn accept(collector: &RnaSeqMetricsCollector, read: &SAMRecord) -> Outcome<i64> {
        let options = &collector.levels.factory.0;
        let mut unit = RnaSeqMetricsCollector::makeChildCollector(options, None, None, None);
        unit.accept_read(read)?;
        Ok(unit.metrics.PF_ALIGNED_BASES)
    }

    /// Picard makes an array for each block, whether or not the read overlaps a gene.
    #[test]
    fn a_block_can_be_too_long_for_an_array() {
        let c = collector("rna-block", 1000);
        for start in [1, 2000] {
            for bases in [i32::MAX - 1, i32::MAX] {
                let error = accept(&c, &read(start, bases)).unwrap_err();
                assert_eq!(error.toString().to_string(), TOO_LONG);
            }
            assert_eq!(accept(&c, &read(start, 100)).unwrap(), 100);
        }
    }

    /// Only a read that overlaps the transcript needs its coverage. The scan doesn't use batches
    /// then, because they add the coverage later.
    #[test]
    fn a_transcript_can_be_too_long_for_an_array() {
        let c = collector("rna-transcript", i32::MAX);
        let error = accept(&c, &read(1, 100)).unwrap_err();
        assert_eq!(error.toString().to_string(), TOO_LONG);
        assert!(c.annotation().is_none());
        assert!(collector("rna-short", 1000).annotation().is_some());
    }
}
