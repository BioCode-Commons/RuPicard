//! Port of `picard/analysis/directed/RnaSeqMetricsCollector.java` (owner: T29).
#![allow(non_snake_case)]
use crate::picard::annotation::locus_function::LocusFunction;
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
    SAMFileHeader, SAMReadGroupRecord, SAMRecordError,
    metrics::MetricsFile,
    util::{Histogram, IntervalList, SequenceUtil},
};
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::collections::{BTreeMap, BTreeSet};
use std::{cell::RefCell, path::Path, rc::Rc};

fn failure(class: &'static str, message: impl Into<String>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into().into()),
    }
}
fn record_failure(e: SAMRecordError) -> JavaException {
    JavaException {
        class: e.className(),
        message: e.getMessageOrNull().map(Into::into),
    }
}
fn illegal(message: impl Into<String>) -> JavaException {
    failure("java.lang.IllegalArgumentException", message)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[allow(non_camel_case_types, clippy::upper_case_acronyms)]
pub enum StrandSpecificity {
    NONE,
    FIRST_READ_TRANSCRIPTION_STRAND,
    SECOND_READ_TRANSCRIPTION_STRAND,
}
impl StrandSpecificity {
    pub fn valueOf(value: &str) -> JResult<Self> {
        match value {
            "NONE" => Ok(Self::NONE),
            "FIRST_READ_TRANSCRIPTION_STRAND" => Ok(Self::FIRST_READ_TRANSCRIPTION_STRAND),
            "SECOND_READ_TRANSCRIPTION_STRAND" => Ok(Self::SECOND_READ_TRANSCRIPTION_STRAND),
            _ => Err(illegal(format!(
                "No enum constant picard.analysis.directed.RnaSeqMetricsCollector.StrandSpecificity.{value}"
            ))),
        }
    }
}

pub struct RnaSeqMetricsCollector {
    pub levels: MultiLevelCollector<RnaSeqFactory>,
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
    ) -> JResult<Self> {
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
        Ok(Self { levels })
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
    ) -> JResult<Self> {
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
    ) -> JResult<OverlapDetector<Interval>> {
        let Some(path) = ribosomalIntervalsFile else {
            return Ok(OverlapDetector::new(0, 0));
        };
        let list = IntervalList::fromFile(path)
            .map_err(|e| failure("htsjdk.samtools.SAMException", e.to_string()))?;
        if SequenceUtil::assertSequenceDictionariesEqual(
            header.getSequenceDictionary(),
            list.getHeader().getSequenceDictionary(),
        )
        .is_err()
        {
            let absolute = |p: &Path| std::path::absolute(p).unwrap_or_else(|_| p.to_owned());
            return Err(failure(
                "picard.PicardException",
                format!(
                    "Sequence dictionaries differ in {} and {}",
                    absolute(samFile).display(),
                    absolute(path).display()
                ),
            ));
        }
        let unique = list.uniqued().map_err(illegal)?;
        OverlapDetector::create(unique.getIntervals()).map_err(illegal)
    }
    pub fn makeIgnoredSequenceIndicesSet(
        header: &SAMFileHeader,
        ignoredSequence: &[String],
    ) -> JResult<BTreeSet<i32>> {
        let mut ignored = BTreeSet::new();
        for name in ignoredSequence {
            let index = header
                .getSequenceDictionary()
                .getSequenceIndex(name.as_str());
            if index < 0 {
                return Err(failure(
                    "picard.PicardException",
                    format!("Unrecognized sequence {name} passed as argument to IGNORE_SEQUENCE"),
                ));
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
    ) -> JResult<Self::Arg> {
        Ok(SAMRecordMultiLevelCollector::makeArg(record, reference))
    }
    fn makeChildCollector(
        &mut self,
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
    ) -> JResult<Option<ChildRef<Self::Child>>> {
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
#[derive(Default)]
pub struct TranscriptCoverage {
    slots: BTreeMap<TxKey, usize>,
    entries: Vec<(GeneTranscript, Vec<i32>)>,
}
impl TranscriptCoverage {
    pub fn insert(&mut self, tx: GeneTranscript, counts: Vec<i32>) {
        let next = self.entries.len();
        let index = *self.slots.entry(key(&tx)).or_insert(next);
        if index == next {
            self.entries.push((tx, counts))
        } else {
            self.entries[index].1 = counts
        }
    }
    fn counts(&mut self, tx: &GeneTranscript) -> JResult<&mut [i32]> {
        let next = self.entries.len();
        let index = *self.slots.entry(key(tx)).or_insert(next);
        if index == next {
            tx.hashCode()?;
            let size = usize::try_from(tx.length()).map_err(|_| {
                failure(
                    "java.lang.NegativeArraySizeException",
                    tx.length().to_string(),
                )
            })?;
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
    pub fn getNumAlignedBases(rec: &SAMRecord) -> JResult<i32> {
        Ok(rec
            .getAlignmentBlocks()
            .map_err(record_failure)?
            .iter()
            .fold(0i32, |n, b| n.wrapping_add(b.getLength())))
    }
    fn copyAndReverse(input: &[f64]) -> Vec<f64> {
        input.iter().rev().copied().collect()
    }
    pub fn getGenesForPickTranscripts(&self) -> Vec<PicardGene> {
        self.options.geneOverlapDetector.getAll()
    }
    fn getGenesWithTranscripts(&self, coverage: &TranscriptCoverage) -> JResult<Vec<PicardGene>> {
        let all: BTreeSet<_> = self
            .getGenesForPickTranscripts()
            .iter()
            .map(gene_key)
            .collect();
        let order = coverage
            .entries
            .iter()
            .map(|(tx, _)| tx.hashCode())
            .collect::<JResult<Vec<_>>>()?;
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
            .collect::<JResult<Vec<_>>>()?;
        Ok(map_order(&hashes)
            .into_iter()
            .map(|i| genes[i].clone())
            .collect())
    }
    pub fn pickTranscripts<'a>(
        &self,
        transcriptCoverage: &'a TranscriptCoverage,
    ) -> JResult<Vec<(GeneTranscript, &'a [i32])>> {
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
                    failure(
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
        means.sort_by(f64::total_cmp);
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
    fn computeCoverageMetrics(&mut self) -> JResult<Histogram<i32>> {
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
        self.metrics.MEDIAN_CV_COVERAGE = cvs.getMedian().map_err(illegal)?;
        self.metrics.MEDIAN_5PRIME_BIAS = five.getMedian().map_err(illegal)?;
        self.metrics.MEDIAN_3PRIME_BIAS = three.getMedian().map_err(illegal)?;
        self.metrics.MEDIAN_5PRIME_TO_3PRIME_BIAS = ratios.getMedian().map_err(illegal)?;
        Ok(normalized)
    }
}
impl PerUnitMetricCollector<Option<RecordRef>> for PerUnitRnaSeqMetricsCollector {
    type File = MetricsFile<i32>;
    fn acceptRecord(&mut self, args: &Option<RecordRef>) -> JResult<()> {
        let rec=args.as_ref().ok_or_else(||failure("java.lang.NullPointerException",r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadFailsVendorQualityCheckFlag()" because "rec" is null"#))?.borrow();
        let rec = &*rec;
        if rec.getReadFailsVendorQualityCheckFlag() {
            return Ok(());
        }
        let metrics = &mut self.metrics;
        let options = &self.options;
        if !rec.isSecondaryAlignment() {
            metrics.PF_BASES = metrics
                .PF_BASES
                .wrapping_add(i64::from(rec.getReadLength()))
        }
        if rec.isSecondaryAlignment() || rec.getReadUnmappedFlag() {
            return Ok(());
        }
        let index = rec.getReferenceIndex().map_err(record_failure)?;
        if options.ignoredSequenceIndices.contains(&index) {
            metrics.IGNORED_READS = metrics.IGNORED_READS.wrapping_add(1);
            return Ok(());
        }
        let start = rec.getAlignmentStart();
        let end = rec.getAlignmentEnd().map_err(record_failure)?;
        let paired = rec.getReadPairedFlag();
        let mateUnmapped = paired && rec.getMateUnmappedFlag().map_err(record_failure)?;
        let fragment = if !paired {
            Some((start, end))
        } else if mateUnmapped || index != rec.getMateReferenceIndex().map_err(record_failure)? {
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
            let mut intersection = 0;
            for overlapping in options
                .ribosomalSequenceOverlapDetector
                .getOverlaps(&interval)
            {
                intersection = intersection.max(
                    overlapping
                        .getIntersectionLength(&interval)
                        .map_err(illegal)?,
                )
            }
            if f64::from(intersection) / f64::from(interval.length())
                >= options.rrnaFragmentPercentage
            {
                let r=metrics.RIBOSOMAL_BASES.as_mut().ok_or_else(||failure("java.lang.NullPointerException",r#"Cannot invoke "java.lang.Long.longValue()" because "this.metrics.RIBOSOMAL_BASES" is null"#))?;
                let aligned = i64::from(Self::getNumAlignedBases(rec)?);
                *r = r.wrapping_add(aligned);
                metrics.PF_ALIGNED_BASES = metrics.PF_ALIGNED_BASES.wrapping_add(aligned);
                return Ok(());
            }
        }
        let genes = options.geneOverlapDetector.getOverlaps(
            &JStr::from(rec.getReferenceName()),
            start,
            end,
        );
        let mut overlapsExon = false;
        for block in rec.getAlignmentBlocks().map_err(record_failure)? {
            let pos = block.getReferenceStart();
            let len = block.getLength();
            let mut functions = vec![Some(LocusFunction::Intergenic); len as usize];
            for gene in &genes {
                for tx in gene.iterator() {
                    let tx = tx?;
                    tx.assignLocusFunctionForRange(pos, Some(&mut functions))?;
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
                            failure("java.lang.NullPointerException", "RIBOSOMAL_BASES is null")
                        })?
                    }
                };
                *counter = counter.wrapping_add(1);
            }
        }
        if !rec.getSupplementaryAlignmentFlag() && overlapsExon && genes.len() == 1 {
            let gene = &genes[0];
            let agrees = rec.getReadNegativeStrandFlag() == gene.isNegativeStrand();
            let first = !paired || rec.getFirstOfPairFlag().map_err(record_failure)?;
            if options.strandSpecificity != StrandSpecificity::NONE {
                let firstAgrees =
                    options.strandSpecificity == StrandSpecificity::FIRST_READ_TRANSCRIPTION_STRAND;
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
                    let cigar = SAMUtils::getMateCigar(rec)
                        .map_err(|e| failure(e.className(), e.getMessage()))?;
                    let length = cigar.map_or(rec.getReadLength(), |c| c.getReferenceLength());
                    let mateStart = rec.getMateAlignmentStart();
                    let fr = rec.getReferenceName() == rec.getMateReferenceName()
                        && SamPairUtil::getPairOrientation(rec)
                            .map_err(|e| failure(e.className(), e.getMessage()))?
                            == PairOrientation::FR;
                    (
                        fr,
                        start.min(mateStart),
                        end.max(mateStart.wrapping_add(length).wrapping_sub(1)),
                    )
                };
                let counter = if !proper || left < gene.getStart() || right > gene.getEnd() {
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
    fn finish(&mut self) -> JResult<()> {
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
    fn addMetricsToFile(&mut self, file: Option<&mut Self::File>) -> JResult<()> {
        let hist = self.computeCoverageMetrics()?;
        let file=file.ok_or_else(||failure("java.lang.NullPointerException",r#"Cannot invoke "htsjdk.samtools.metrics.MetricsFile.addMetric(htsjdk.samtools.metrics.MetricBase)" because "file" is null"#))?;
        file.addMetric(self.metrics.to_metric_base());
        file.addHistogram(hist);
        Ok(())
    }
}
