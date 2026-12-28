//! Port of `picard/analysis/AlignmentSummaryMetricsCollector.java` (owner: T11).

#![allow(non_snake_case)]
use super::{
    adapter_utility::AdapterUtility,
    alignment_summary_metrics::{AlignmentSummaryMetrics, Category},
    chimera_util::{ChimeraUtil, OrientationSet},
    metric_accumulation_level::MetricAccumulationLevel,
};
use crate::picard::analysis::single_pass_sam_program::MetricsRead;
use crate::picard::{
    metrics::{
        multi_level_collector::{ChildRef, CollectorFactory, MultiLevelCollector},
        multilevel_metrics::MetricBean,
        per_unit_metric_collector::PerUnitMetricCollector,
        sam_record_and_reference::{RecordRef, ReferenceRef, SAMRecordAndReference},
        sam_record_and_reference_multi_level_collector::SAMRecordAndReferenceMultiLevelCollector,
    },
    util::math_util::divide,
};
use ruhtsjdk::htsjdk::samtools::util::{CoordMath, Histogram, HistogramKey, SequenceUtil as Seq};
use ruhtsjdk::htsjdk::samtools::{AlignmentBlock, CigarOperator as Op, SAMRecord, SAMTagValue};
use ruhtsjdk::htsjdk::samtools::{
    Cigar, SAMReadGroupRecord, SAMRecordError, metrics::MetricsFile, reference::ReferenceSequence,
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{cell::RefCell, rc::Rc};

use super::single_pass_sam_program::PendingMetrics;

const MAPPING_QUALITY_THRESHOLD: i32 = 20;
const BASE_QUALITY_THRESHOLD: i8 = 20;

// Called only with checked, unexposed BAM bases. The count and read-name
// length come from the retained BAM header. All other cases still use
// SAMRecord's checked decoder, including clipping and malformed opcodes.
fn pending_alignment_length(record: &SAMRecord, length: usize) -> Option<i32> {
    if record.getCigarLength().ok()? != 1 {
        return None;
    }
    let name = usize::try_from(record.getReadNameLength().ok()?).ok()?;
    let words = record
        .getVariableBinaryRepresentation()?
        .get(name.checked_add(1)?..)?;
    single_match_length(words, length)
}

fn single_match_length(words: &[u8], length: usize) -> Option<i32> {
    let word = u32::from_le_bytes(*words.first_chunk::<4>()?);
    let len = word >> 4;
    // BAM opcodes M, = and X consume the same number of read and reference bases.
    (matches!(word & 15, 0 | 7 | 8) && len != 0 && len as usize == length).then_some(len as i32)
}

fn exception(class: &'static str, message: impl Into<String>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into().into()),
    }
}
fn record_error(e: SAMRecordError) -> JavaException {
    JavaException {
        class: e.className(),
        message: e.getMessageOrNull().map(Into::into),
    }
}
fn histogram_error(msg: String) -> JavaException {
    exception(
        if msg.starts_with("Cannot ") {
            "java.lang.NullPointerException"
        } else {
            "java.lang.IllegalArgumentException"
        },
        msg,
    )
}
fn element(slice: &[u8], index: i32) -> JResult<u8> {
    slice.get(index as usize).copied().ok_or_else(|| {
        exception(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!("Index {index} out of bounds for length {}", slice.len()),
        )
    })
}
fn missing_file() -> JavaException {
    exception(
        "java.lang.NullPointerException",
        r#"Cannot invoke "htsjdk.samtools.metrics.MetricsFile.addMetric(htsjdk.samtools.metrics.MetricBase)" because "file" is null"#,
    )
}
pub struct AlignmentOptions {
    doRefMetrics: bool,
    adapterUtility: AdapterUtility,
    maxInsertSize: i32,
    expectedOrientations: OrientationSet,
    isBisulfiteSequenced: bool,
}
pub struct AlignmentFactory(Rc<AlignmentOptions>);
pub struct AlignmentSummaryMetricsCollector {
    pub levels: MultiLevelCollector<AlignmentFactory>,
}
impl AlignmentSummaryMetricsCollector {
    pub fn new(
        accumulationLevels: &[MetricAccumulationLevel],
        samRgRecords: &[SAMReadGroupRecord],
        doRefMetrics: bool,
        adapterSequence: &[String],
        maxInsertSize: i32,
        expectedOrientations: OrientationSet,
        isBisulfiteSequenced: bool,
    ) -> JResult<Self> {
        let adapterUtility =
            AdapterUtility::from_strings(adapterSequence.iter().map(String::as_str))?;
        let mut levels = MultiLevelCollector::new(AlignmentFactory(Rc::new(AlignmentOptions {
            doRefMetrics,
            adapterUtility,
            maxInsertSize,
            expectedOrientations,
            isBisulfiteSequenced,
        })));
        let groups = samRgRecords.iter().cloned().map(Some).collect::<Vec<_>>();
        levels.setup(Some(accumulationLevels), Some(&groups))?;
        Ok(Self { levels })
    }
    pub fn makeChildCollector(
        options: Rc<AlignmentOptions>,
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
    ) -> GroupAlignmentSummaryMetricsPerUnitMetricCollector {
        GroupAlignmentSummaryMetricsPerUnitMetricCollector::new(options, sample, library, readGroup)
    }
    pub fn acceptRecord(&mut self, rec: RecordRef, reference: Option<ReferenceRef>) -> JResult<()> {
        if !rec.borrow().isSecondaryOrSupplementary() {
            self.levels.acceptRecord(Some(rec), reference)?;
        }
        Ok(())
    }
    pub fn getTotalCigarOperatorCount(cigar: &Cigar, op: Op) -> i32 {
        cigar
            .getCigarElements()
            .iter()
            .filter(|el| el.getOperator() == op)
            .map(|el| el.getLength())
            .fold(0, i32::wrapping_add)
    }
    pub fn get3PrimeSoftClippedBases(cigar: &Cigar, negativeStrand: bool) -> i32 {
        let elements = cigar.getCigarElements();
        let mut found = false;
        let mut count = 0i32;
        for i in 0..elements.len() {
            let el = &elements[if negativeStrand {
                elements.len() - 1 - i
            } else {
                i
            }];
            if !el.getOperator().isClipping() {
                found = true
            } else if found && el.getOperator() == Op::S {
                count = count.wrapping_add(el.getLength())
            }
        }
        count
    }
}
impl CollectorFactory for AlignmentFactory {
    type Arg = SAMRecordAndReference;
    type Child = GroupAlignmentSummaryMetricsPerUnitMetricCollector;
    fn makeArg(
        &mut self,
        record: Option<RecordRef>,
        reference: Option<ReferenceRef>,
    ) -> JResult<Self::Arg> {
        Ok(SAMRecordAndReferenceMultiLevelCollector::makeArg(
            record, reference,
        ))
    }
    fn makeChildCollector(
        &mut self,
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
    ) -> JResult<Option<ChildRef<Self::Child>>> {
        Ok(Some(Rc::new(RefCell::new(
            AlignmentSummaryMetricsCollector::makeChildCollector(
                self.0.clone(),
                sample,
                library,
                readGroup,
            ),
        ))))
    }
}

pub struct GroupAlignmentSummaryMetricsPerUnitMetricCollector {
    pub unpairedCollector: IndividualAlignmentSummaryMetricsCollector,
    pub firstOfPairCollector: IndividualAlignmentSummaryMetricsCollector,
    pub secondOfPairCollector: IndividualAlignmentSummaryMetricsCollector,
    pub pairCollector: IndividualAlignmentSummaryMetricsCollector,
}
impl GroupAlignmentSummaryMetricsPerUnitMetricCollector {
    pub fn new(
        options: Rc<AlignmentOptions>,
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
    ) -> Self {
        let make = |category| {
            IndividualAlignmentSummaryMetricsCollector::new(
                options.clone(),
                category,
                sample,
                library,
                readGroup,
            )
        };
        Self {
            unpairedCollector: make(Category::UNPAIRED),
            firstOfPairCollector: make(Category::FIRST_OF_PAIR),
            secondOfPairCollector: make(Category::SECOND_OF_PAIR),
            pairCollector: make(Category::PAIR),
        }
    }
    // The projected iterator has checked a mapped, QC-passing proper pair
    // with one M, a nonzero mapping quality and no noise or split-read tag.
    // This path requires the all-reads collector and no reference sequence.
    pub(super) fn accept_aligned_pair(
        &mut self,
        input: &super::single_pass_sam_program::PackedQuality<'_>,
        pair: ruhtsjdk::htsjdk::samtools::MetricAlignment,
    ) {
        let end = if input.second {
            &mut self.secondOfPairCollector
        } else {
            &mut self.firstOfPairCollector
        };
        let options = &end.options;
        let length = input.qualities.len() as i32;
        let high = pair.mapping_quality >= MAPPING_QUALITY_THRESHOLD;
        let candidate = pair
            .mate_quality
            .is_none_or(|mq| mq >= MAPPING_QUALITY_THRESHOLD && high);
        let read = ReadCounts {
            total: true,
            pass: true,
            length: Some(length),
            unclipped: Some(length),
            aligned: true,
            positive: !input.reverse,
            in_pair: true,
            chimera_candidate: candidate,
            chimeric: candidate
                && (pair.insert_size.wrapping_abs() > options.maxInsertSize
                    || !options
                        .expectedOrientations
                        .contains(&input.orientation(pair))),
            ..ReadCounts::default()
        };
        let mut quality = QualityCounts {
            hq_reads: i64::from(high),
            mismatches: Some((0, 0)),
            ..QualityCounts::default()
        };
        quality.add_unreferenced_counts(length as i64, input.qualities, high);
        if super::single_pass_sam_program::may_have_no_calls(input.packed) {
            quality.packed_no_calls(input.packed, input.reverse, length);
        }
        end.apply_read(&read);
        end.apply_quality(&quality);
        self.pairCollector.apply_read(&read);
        self.pairCollector.apply_quality(&quality);
    }

    pub(super) fn accept_borrowed(
        &mut self,
        read: &MetricsRead<'_>,
        reference: Option<&ReferenceRef>,
    ) -> JResult<()> {
        let record = read.record;
        let tags = read.tags_with_bases();
        if tags.is_none() {
            record.getReadGroup().map_err(record_error)?;
        }
        let reference = reference.map(|s| s.borrow());
        self.accept_read(record, reference.as_deref(), tags)
    }

    fn accept_read(
        &mut self,
        record: &SAMRecord,
        reference: Option<&ReferenceSequence>,
        tags: Option<PendingMetrics<'_>>,
    ) -> JResult<()> {
        if !record.getReadPairedFlag() {
            return self
                .unpairedCollector
                .accept_read(record, reference, None, tags);
        }
        let end = if record.getFirstOfPairFlag().map_err(record_error)? {
            &mut self.firstOfPairCollector
        } else {
            &mut self.secondOfPairCollector
        };
        end.accept_read(record, reference, Some(&mut self.pairCollector), tags)
    }
}
impl PerUnitMetricCollector<SAMRecordAndReference>
    for GroupAlignmentSummaryMetricsPerUnitMetricCollector
{
    type File = MetricsFile<i32>;
    fn acceptRecord(&mut self, args: &SAMRecordAndReference) -> JResult<()> {
        let rec=args.getSamRecord().ok_or_else(||exception("java.lang.NullPointerException",r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadPairedFlag()" because the return value of "picard.metrics.SAMRecordAndReference.getSamRecord()" is null"#))?;
        let reference = args.getReferenceSequence();
        let reference = reference.as_ref().map(|s| s.borrow());
        self.accept_read(&rec.borrow(), reference.as_deref(), None)
    }
    fn finish(&mut self) -> JResult<()> {
        self.unpairedCollector.finish()?;
        self.firstOfPairCollector.finish()?;
        self.secondOfPairCollector.finish()?;
        self.pairCollector.finish()
    }
    fn addMetricsToFile(&mut self, mut file: Option<&mut Self::File>) -> JResult<()> {
        // The first mate alone controls whether all three paired categories are emitted.
        let first = self.firstOfPairCollector.getMetrics().TOTAL_READS;
        if first > 0 {
            self.pairCollector.getMetrics().BAD_CYCLES = self
                .firstOfPairCollector
                .getMetrics()
                .BAD_CYCLES
                .wrapping_add(self.secondOfPairCollector.getMetrics().BAD_CYCLES);
            self.firstOfPairCollector
                .addMetricsToFile(file.as_deref_mut())?;
            self.secondOfPairCollector
                .addMetricsToFile(file.as_deref_mut())?;
            self.pairCollector.addMetricsToFile(file.as_deref_mut())?;
        }
        if self.unpairedCollector.getMetrics().TOTAL_READS > 0 || first == 0 {
            self.unpairedCollector.addMetricsToFile(file)?;
        }
        Ok(())
    }
}

// Keep read-level observations on the stack so the pair collector can
// reuse the end's CIGAR, adapter, and chimera checks after it succeeds.
#[derive(Default)]
struct ReadCounts {
    total: bool,
    pass: bool,
    noise: bool,
    length: Option<i32>,
    unclipped: Option<i32>,
    single_alignment: Option<AlignmentBlock>,
    adapter: bool,
    hard: i32,
    soft: i32,
    three_prime: i32,
    aligned: bool,
    improper: bool,
    positive: bool,
    in_pair: bool,
    chimera_candidate: bool,
    chimeric: bool,
}

// A paired record contributes the same base-level observations to its
// end and the pair. The vector allocates only on mismatches and no-calls.
#[derive(Default)]
struct QualityCounts {
    hq_reads: i64,
    aligned: i64,
    hq_aligned: i64,
    q20: i64,
    non_bisulfite: i64,
    hq_non_bisulfite: i64,
    bad_cycles: Vec<i32>,
    mismatches: Option<(i64, i64)>,
    indels: i64,
}

impl QualityCounts {
    fn no_calls(&mut self, read: &[u8], reverse: bool, full_length: i32) {
        // BAD_CYCLES is indexed within the block, with strand-relative
        // coordinates measured against the length of the complete read.
        if read
            .iter()
            .fold(false, |seen, &base| seen | Seq::isNoCall(base))
        {
            for (i, &base) in read.iter().enumerate() {
                if Seq::isNoCall(base) {
                    self.bad_cycles
                        .push(CoordMath::getCycle(reverse, full_length, i as i32));
                }
            }
        }
    }

    fn add_unreferenced_block(
        &mut self,
        read: &[u8],
        quals: &[u8],
        high: bool,
        reverse: bool,
        full_length: i32,
    ) {
        self.add_unreferenced_counts(read.len() as i64, quals, high);
        self.no_calls(read, reverse, full_length);
    }

    fn packed_no_calls(&mut self, packed: &[u8], reverse: bool, length: i32) {
        for (index, &byte) in packed.iter().enumerate() {
            let offset = (index * 2) as i32;
            if byte >> 4 == 15 {
                self.bad_cycles
                    .push(CoordMath::getCycle(reverse, length, offset));
            }
            if byte & 15 == 15 && offset + 1 < length {
                self.bad_cycles
                    .push(CoordMath::getCycle(reverse, length, offset + 1));
            }
        }
    }

    fn add_unreferenced_counts(&mut self, size: i64, quals: &[u8], high: bool) {
        self.aligned += size;
        self.non_bisulfite += size;
        if high {
            self.hq_aligned += size;
            self.hq_non_bisulfite += size;
            for chunk in quals.chunks(255) {
                self.q20 += i64::from(
                    chunk
                        .iter()
                        .map(|&v| u8::from(v as i8 >= BASE_QUALITY_THRESHOLD))
                        .sum::<u8>(),
                );
            }
        }
    }
}

// Lengths and mismatch counts typically repeat across many reads. Keep
// the first key in a local bin until a caller can observe the histogram.
// Every update remains an individual f64 addition in input order.
struct PrivateHistogram<K: HistogramKey> {
    bins: Histogram<K>,
    state: BinState<K>,
}

enum BinState<K> {
    Empty,
    First(K, f64),
    Shared,
}

impl<K: HistogramKey + Copy + Eq> PrivateHistogram<K> {
    fn new(bins: Histogram<K>) -> Self {
        Self {
            bins,
            state: BinState::Empty,
        }
    }

    fn increment(&mut self, key: K) {
        match &mut self.state {
            BinState::First(id, count) if *id == key => *count += 1.0,
            BinState::Empty => self.state = BinState::First(key, 1.0),
            _ => self.bins.increment(key),
        }
    }

    fn expose(&mut self) -> &mut Histogram<K> {
        // Histogram::copyOf shares existing bin values. After the first
        // observation, all increments must immediately update those values.
        if let BinState::First(id, count) = std::mem::replace(&mut self.state, BinState::Shared) {
            self.bins.incrementBy(id, count);
        }
        &mut self.bins
    }
}

pub struct IndividualAlignmentSummaryMetricsCollector {
    options: Rc<AlignmentOptions>,
    metrics: AlignmentSummaryMetrics,
    readLengthHistogram: PrivateHistogram<i32>,
    alignedReadLengthHistogram: PrivateHistogram<i32>,
    mismatchHistogram: PrivateHistogram<i64>,
    hqMismatchHistogram: PrivateHistogram<i64>,
    badCycleHistogram: Histogram<i32>,
    numPositiveStrand: i64,
    chimeras: i64,
    chimerasDenominator: i64,
    adapterReads: i64,
    indels: i64,
    numSoftClipped: i64,
    num3PrimeSoftClippedBases: i64,
    numReadsWith3PrimeSoftClips: i64,
    numHardClipped: i64,
    nonBisulfiteAlignedBases: i64,
    hqNonBisulfiteAlignedBases: i64,
}
impl IndividualAlignmentSummaryMetricsCollector {
    pub fn new(
        options: Rc<AlignmentOptions>,
        pairingCategory: Category,
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
    ) -> Self {
        let mut metrics = AlignmentSummaryMetrics::new();
        metrics.CATEGORY = Some(pairingCategory);
        metrics.SAMPLE = sample.map(str::to_owned);
        metrics.LIBRARY = library.map(str::to_owned);
        metrics.READ_GROUP = readGroup.map(str::to_owned);
        Self {
            options,
            metrics,
            readLengthHistogram: PrivateHistogram::new(Histogram::withLabels(
                "count",
                "readLength",
            )),
            alignedReadLengthHistogram: PrivateHistogram::new(Histogram::withLabels(
                "count",
                "alignedReadLength",
            )),
            mismatchHistogram: PrivateHistogram::new(Histogram::new()),
            hqMismatchHistogram: PrivateHistogram::new(Histogram::new()),
            badCycleHistogram: Histogram::new(),
            numPositiveStrand: 0,
            chimeras: 0,
            chimerasDenominator: 0,
            adapterReads: 0,
            indels: 0,
            numSoftClipped: 0,
            num3PrimeSoftClippedBases: 0,
            numReadsWith3PrimeSoftClips: 0,
            numHardClipped: 0,
            nonBisulfiteAlignedBases: 0,
            hqNonBisulfiteAlignedBases: 0,
        }
    }
    fn getUnclippedBaseCount(cigar: &Cigar) -> i32 {
        cigar
            .getCigarElements()
            .iter()
            .filter(|el| el.getOperator().consumesReadBases() && !el.getOperator().isClipping())
            .map(|el| el.getLength())
            .fold(0, i32::wrapping_add)
    }
    fn collectReadData(
        &self,
        record: &SAMRecord,
        read: &mut ReadCounts,
        tags: Option<PendingMetrics<'_>>,
    ) -> JResult<()> {
        if record.getSupplementaryAlignmentFlag() {
            return Ok(());
        }
        read.total = true;
        if record.getReadFailsVendorQualityCheckFlag() {
            return Ok(());
        }
        read.pass = true;
        read.noise = tags.is_none() && Self::isNoiseRead(record)?;
        let bases = tags.and_then(|t| t.bases).or_else(|| record.getReadBases());
        read.length = Some(bases.unwrap_or_default().len() as i32);
        // Only fully checked, single-operation BAM alignments arrive with
        // a known span. Keep the decoded path for SAM, CRAM and mixed CIGARs.
        enum Shape<'a> {
            Aligned(i32),
            Other(&'a Cigar),
        }
        let known_span = tags
            .and_then(|t| t.bases)
            .and_then(|b| pending_alignment_length(record, b.len()));
        let shape = if let Some(length) = known_span {
            Shape::Aligned(length)
        } else {
            let cigar = record.getCigar().map_err(record_error)?;
            match cigar.getCigarElements() {
                [element] if element.getOperator().isAlignment() => {
                    Shape::Aligned(element.getLength())
                }
                _ => Shape::Other(cigar),
            }
        };
        match shape {
            Shape::Aligned(length) => {
                read.unclipped = Some(length);
                read.adapter = self.options.adapterUtility.isAdapter(Some(record))?;
                if record.getReadUnmappedFlag() {
                    return Ok(());
                }
                read.single_alignment =
                    Some(AlignmentBlock::new(1, record.getAlignmentStart(), length));
            }
            Shape::Other(cigar) => {
                read.unclipped = Some(Self::getUnclippedBaseCount(cigar));
                read.adapter = self.options.adapterUtility.isAdapter(Some(record))?;
                read.hard =
                    AlignmentSummaryMetricsCollector::getTotalCigarOperatorCount(cigar, Op::H);
                if record.getReadUnmappedFlag() {
                    return Ok(());
                }
                read.soft =
                    AlignmentSummaryMetricsCollector::getTotalCigarOperatorCount(cigar, Op::S);
                let three = AlignmentSummaryMetricsCollector::get3PrimeSoftClippedBases(
                    cigar,
                    record.getReadNegativeStrandFlag(),
                );
                if three > 0 {
                    read.three_prime = three;
                }
            }
        }
        if !self.options.doRefMetrics {
            return Ok(());
        }
        read.aligned = true;
        read.improper =
            record.getReadPairedFlag() && !record.getProperPairFlag().map_err(record_error)?;
        read.positive = !record.getReadNegativeStrandFlag();
        if record.getReadPairedFlag() && !record.getMateUnmappedFlag().map_err(record_error)? {
            read.in_pair = true;
            let mate = match tags {
                Some(tags) => tags.mate_quality,
                None => record
                    .getIntegerAttribute("MQ")
                    .map_err(|e| record_error(e.into()))?,
            };
            // A missing mate MQ bypasses both quality tests in the stock expression.
            if mate.is_none_or(|mq| {
                mq >= MAPPING_QUALITY_THRESHOLD
                    && record.getMappingQuality() >= MAPPING_QUALITY_THRESHOLD
            }) {
                read.chimera_candidate = true;
                read.chimeric = if let Some(orientation) =
                    tags.and_then(|t| t.orientation_with_span(record, known_span))
                {
                    record.getInferredInsertSize().wrapping_abs() > self.options.maxInsertSize
                        || !self.options.expectedOrientations.contains(&orientation)
                } else {
                    ChimeraUtil::isChimeric(
                        Some(record),
                        self.options.maxInsertSize,
                        Some(&self.options.expectedOrientations),
                    )?
                };
            }
        } else if record.getMappingQuality() >= MAPPING_QUALITY_THRESHOLD {
            read.chimera_candidate = true;
            read.chimeric = tags.is_none()
                && record
                    .getAttribute("SA")
                    .map_err(|e| record_error(e.into()))?
                    .is_some();
        }
        Ok(())
    }
    fn apply_read(&mut self, read: &ReadCounts) {
        let m = &mut self.metrics;
        m.TOTAL_READS += i64::from(read.total);
        m.PF_READS += i64::from(read.pass);
        m.PF_NOISE_READS += i64::from(read.noise);
        if let Some(length) = read.length {
            self.readLengthHistogram.increment(length);
        }
        if let Some(length) = read.unclipped {
            self.alignedReadLengthHistogram.increment(length);
        }
        self.adapterReads += i64::from(read.adapter);
        self.numHardClipped += i64::from(read.hard);
        self.numSoftClipped += i64::from(read.soft);
        self.num3PrimeSoftClippedBases += i64::from(read.three_prime);
        self.numReadsWith3PrimeSoftClips += i64::from(read.three_prime > 0);
        m.PF_READS_ALIGNED += i64::from(read.aligned);
        m.PF_READS_IMPROPER_PAIRS += i64::from(read.improper);
        self.numPositiveStrand += i64::from(read.positive);
        m.READS_ALIGNED_IN_PAIRS += i64::from(read.in_pair);
        self.chimerasDenominator += i64::from(read.chimera_candidate);
        self.chimeras += i64::from(read.chimeric);
    }

    fn accept_read(
        &mut self,
        record: &SAMRecord,
        reference: Option<&ReferenceSequence>,
        pair: Option<&mut Self>,
        tags: Option<PendingMetrics<'_>>,
    ) -> JResult<()> {
        if record.isSecondaryAlignment() {
            return Ok(());
        }
        let mut read = ReadCounts::default();
        let result = self.collectReadData(record, &mut read, tags);
        self.apply_read(&read);
        result?;
        let mut quality = QualityCounts::default();
        // Preserve partial updates on a malformed read. The pair collector
        // must not see the record until its first or second end succeeds.
        let result = self.collectQualityData(
            record,
            reference,
            read.single_alignment.as_ref(),
            tags,
            &mut quality,
        );
        self.apply_quality(&quality);
        result?;
        if let Some(pair) = pair {
            if !Rc::ptr_eq(&self.options, &pair.options) {
                return pair.accept_read(record, reference, None, tags);
            }
            pair.apply_read(&read);
            pair.apply_quality(&quality);
        }
        Ok(())
    }

    fn apply_quality(&mut self, q: &QualityCounts) {
        let m = &mut self.metrics;
        m.PF_HQ_ALIGNED_READS += q.hq_reads;
        m.PF_ALIGNED_BASES += q.aligned;
        m.PF_HQ_ALIGNED_BASES += q.hq_aligned;
        m.PF_HQ_ALIGNED_Q20_BASES += q.q20;
        self.nonBisulfiteAlignedBases += q.non_bisulfite;
        self.hqNonBisulfiteAlignedBases += q.hq_non_bisulfite;
        for &cycle in &q.bad_cycles {
            self.badCycleHistogram.increment(cycle);
        }
        if let Some((all, hq)) = q.mismatches {
            self.mismatchHistogram.increment(all);
            self.hqMismatchHistogram.increment(hq);
        }
        self.indels += q.indels;
    }

    fn collectQualityData(
        &self,
        record: &SAMRecord,
        reference: Option<&ReferenceSequence>,
        single_alignment: Option<&AlignmentBlock>,
        tags: Option<PendingMetrics<'_>>,
        q: &mut QualityCounts,
    ) -> JResult<()> {
        let bases = tags
            .and_then(|t| t.bases)
            .or_else(|| record.getReadBases())
            .unwrap_or_default();
        let reverse = record.getReadNegativeStrandFlag();
        let cycle = |i| CoordMath::getCycle(reverse, bases.len() as i32, i);
        if record.getReadUnmappedFlag()
            || record.getReadFailsVendorQualityCheckFlag()
            || !self.options.doRefMetrics
        {
            q.no_calls(bases, reverse, bases.len() as i32);
            return Ok(());
        }
        let hq = Self::isHighQualityMapping(record);
        if hq && !record.getSupplementaryAlignmentFlag() {
            q.hq_reads += 1
        }
        let seq = reference.map(ReferenceSequence::getBases);
        let len = seq.map_or(i32::MAX, |s| s.len() as i32);
        let quals = tags
            .and_then(|t| t.qualities)
            .or_else(|| record.getBaseQualities())
            .unwrap_or_default();
        let mut mismatchCount = 0i64;
        let mut hqMismatchCount = 0i64;
        let blocks = match single_alignment {
            Some(block) => std::slice::from_ref(block),
            None => record.getAlignmentBlocks().map_err(record_error)?,
        };
        for block in blocks {
            let start = block.getReadStart().wrapping_sub(1);
            let pos = block.getReferenceStart().wrapping_sub(1);
            // Without a reference every aligned base is a non-conversion.
            // Check the spans before updating counts. Malformed blocks retain
            // the scalar path and its exact sequence of partial updates.
            let width = block.getLength();
            if seq.is_none()
                && start >= 0
                && width >= 0
                && pos.checked_add(width).is_some()
                && let Some(end) = start.checked_add(width)
                && let Some(read) = bases.get(start as usize..end as usize)
                && (!hq || end as usize <= quals.len())
            {
                // A low quality block need not have a quality array.
                let values = if hq {
                    &quals[start as usize..end as usize]
                } else {
                    &[]
                };
                q.add_unreferenced_block(read, values, hq, reverse, bases.len() as i32);
                continue;
            }
            for i in 0..block.getLength() {
                let r = pos.wrapping_add(i);
                if r >= len {
                    break;
                }
                let k = start.wrapping_add(i);
                let (mut mismatch, mut conversion) = (false, false);
                if let Some(seq) = seq {
                    let read = element(bases, k)?;
                    mismatch = !Seq::basesEqual(read, element(seq, r)?);
                    // Picard's bisulfite comparison intentionally uses the read index for both arrays.
                    let matches = self.options.isBisulfiteSequenced
                        && Seq::bisulfiteBasesEqualOnStrand(reverse, read, element(seq, k)?);
                    conversion = mismatch && matches;
                    mismatch = mismatch && !matches;
                }
                mismatchCount += i64::from(mismatch);
                q.aligned += 1;
                q.non_bisulfite += i64::from(!conversion);
                if hq {
                    q.hq_aligned += 1;
                    q.hq_non_bisulfite += i64::from(!conversion);
                    if element(quals, k)? as i8 >= BASE_QUALITY_THRESHOLD {
                        q.q20 += 1
                    }
                    hqMismatchCount += i64::from(mismatch);
                }
                // BAD_CYCLES restarts its offset in every alignment block.
                if mismatch || Seq::isNoCall(element(bases, k)?) {
                    q.bad_cycles.push(cycle(i));
                }
            }
        }
        q.mismatches = Some((mismatchCount, hqMismatchCount));
        if single_alignment.is_none() {
            for el in record.getCigar().map_err(record_error)?.getCigarElements() {
                if matches!(el.getOperator(), Op::I | Op::D) {
                    q.indels += 1
                }
            }
        }
        Ok(())
    }
    fn isNoiseRead(record: &SAMRecord) -> JResult<bool> {
        Ok(matches!(
            record
                .getAttribute("XN")
                .map_err(|e| record_error(e.into()))?,
            Some(SAMTagValue::Integer(1))
        ))
    }
    fn isHighQualityMapping(record: &SAMRecord) -> bool {
        !record.getReadFailsVendorQualityCheckFlag()
            && record.getMappingQuality() >= MAPPING_QUALITY_THRESHOLD
    }
    pub fn getMetrics(&mut self) -> &mut AlignmentSummaryMetrics {
        &mut self.metrics
    }
    pub fn getReadHistogram(&mut self) -> &mut Histogram<i32> {
        self.readLengthHistogram.expose()
    }
    pub fn getAlignedReadHistogram(&mut self) -> &mut Histogram<i32> {
        self.alignedReadLengthHistogram.expose()
    }
}
impl PerUnitMetricCollector<SAMRecordAndReference> for IndividualAlignmentSummaryMetricsCollector {
    type File = MetricsFile<i32>;
    fn acceptRecord(&mut self, args: &SAMRecordAndReference) -> JResult<()> {
        let rec=args.getSamRecord().ok_or_else(||exception("java.lang.NullPointerException",r#"Cannot invoke "htsjdk.samtools.SAMRecord.isSecondaryAlignment()" because "record" is null"#))?;
        let record = rec.borrow();
        let reference = args.getReferenceSequence();
        let reference = reference.as_ref().map(|s| s.borrow());
        self.accept_read(&record, reference.as_deref(), None, None)
    }
    fn finish(&mut self) -> JResult<()> {
        let m = &mut self.metrics;
        if m.PF_READS <= 0 {
            if m.TOTAL_READS > 0 {
                return Err(exception(
                    "picard.PicardException",
                    "Input file contains no PF_READS.",
                ));
            }
            return Ok(());
        }
        m.PCT_PF_READS = m.PF_READS as f64 / m.TOTAL_READS as f64;
        m.PCT_ADAPTER = self.adapterReads as f64 / m.PF_READS as f64;
        let h = self.readLengthHistogram.expose();
        m.MEAN_READ_LENGTH = h.getMean().map_err(histogram_error)?;
        m.SD_READ_LENGTH = h.getStandardDeviation().map_err(histogram_error)?;
        m.MEDIAN_READ_LENGTH = h.getMedian().map_err(histogram_error)?;
        m.MAD_READ_LENGTH = h.getMedianAbsoluteDeviation().map_err(histogram_error)?;
        m.MIN_READ_LENGTH = h.getMin().map_err(histogram_error)?;
        m.MAX_READ_LENGTH = h.getMax().map_err(histogram_error)?;
        m.BAD_CYCLES = self
            .badCycleHistogram
            .values()
            .filter(|bin| bin.getValue() / m.TOTAL_READS as f64 >= 0.8)
            .count() as i64;
        if self.options.doRefMetrics {
            let total = h.getSum().map_err(histogram_error)?;
            m.PCT_PF_READS_ALIGNED = divide(m.PF_READS_ALIGNED as f64, m.PF_READS as f64);
            m.PCT_READS_ALIGNED_IN_PAIRS =
                divide(m.READS_ALIGNED_IN_PAIRS as f64, m.PF_READS_ALIGNED as f64);
            m.PCT_PF_READS_IMPROPER_PAIRS =
                divide(m.PF_READS_IMPROPER_PAIRS as f64, m.PF_READS_ALIGNED as f64);
            m.MEAN_ALIGNED_READ_LENGTH = self
                .alignedReadLengthHistogram
                .expose()
                .getMean()
                .map_err(histogram_error)?;
            m.STRAND_BALANCE = divide(self.numPositiveStrand as f64, m.PF_READS_ALIGNED as f64);
            m.PCT_CHIMERAS = divide(self.chimeras as f64, self.chimerasDenominator as f64);
            m.PF_INDEL_RATE = divide(self.indels as f64, m.PF_ALIGNED_BASES as f64);
            m.PF_MISMATCH_RATE = divide(
                self.mismatchHistogram
                    .expose()
                    .getSum()
                    .map_err(histogram_error)?,
                self.nonBisulfiteAlignedBases as f64,
            );
            m.PF_HQ_ERROR_RATE = divide(
                self.hqMismatchHistogram
                    .expose()
                    .getSum()
                    .map_err(histogram_error)?,
                self.hqNonBisulfiteAlignedBases as f64,
            );
            m.PCT_HARDCLIP = divide(self.numHardClipped as f64, total);
            m.PCT_SOFTCLIP = divide(self.numSoftClipped as f64, total);
            m.AVG_POS_3PRIME_SOFTCLIP_LENGTH = divide(
                self.num3PrimeSoftClippedBases as f64,
                self.numReadsWith3PrimeSoftClips as f64,
            );
            m.PF_HQ_MEDIAN_MISMATCHES = self
                .hqMismatchHistogram
                .expose()
                .getMedian()
                .map_err(histogram_error)?;
        }
        Ok(())
    }
    fn addMetricsToFile(&mut self, file: Option<&mut Self::File>) -> JResult<()> {
        file.ok_or_else(missing_file)?
            .addMetric(self.metrics.to_metric_base());
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::{Histogram, PrivateHistogram, single_match_length};

    #[test]
    fn packed_no_call_cycles_ignore_the_unused_low_nibble() {
        let alphabet = b"=ACMGRSVTWYHKDBN";
        for byte in 0_u8..=255 {
            let packed = [byte, 0xff, byte];
            let mut bases = Vec::new();
            for value in packed {
                bases.extend([
                    alphabet[(value >> 4) as usize],
                    alphabet[(value & 15) as usize],
                ]);
            }
            for len in 1_usize..=6 {
                for reverse in [false, true] {
                    let mut expected = super::QualityCounts::default();
                    expected.no_calls(&bases[..len], reverse, len as i32);
                    let mut actual = super::QualityCounts::default();
                    let frame = &packed[..len.div_ceil(2)];
                    if super::super::single_pass_sam_program::may_have_no_calls(frame) {
                        actual.packed_no_calls(frame, reverse, len as i32);
                    }
                    assert_eq!(expected.bad_cycles, actual.bad_cycles);
                }
            }
        }
    }

    #[test]
    fn packed_no_call_checks_keep_signed_quality_thresholds() {
        let quals: Vec<_> = (0_u8..=255).cycle().take(769).collect();
        for len in [1, 254, 255, 256, 511, 768, 769] {
            for high in [false, true] {
                let mut expected = super::QualityCounts::default();
                expected.add_unreferenced_block(
                    &vec![b'A'; len],
                    &quals[..len],
                    high,
                    true,
                    len as i32,
                );
                let mut actual = super::QualityCounts::default();
                actual.add_unreferenced_counts(len as i64, &quals[..len], high);
                assert_eq!(expected.aligned, actual.aligned);
                assert_eq!(expected.non_bisulfite, actual.non_bisulfite);
                assert_eq!(expected.hq_aligned, actual.hq_aligned);
                assert_eq!(expected.hq_non_bisulfite, actual.hq_non_bisulfite);
                let n = quals[..len]
                    .iter()
                    .filter(|&&v| high && v as i8 >= super::BASE_QUALITY_THRESHOLD)
                    .count();
                assert_eq!(n as i64, actual.q20);
            }
        }
    }

    #[test]
    fn private_bin_preserves_mixed_counts_and_shared_copies() {
        let mut actual = PrivateHistogram::new(Histogram::withLabels("count", "length"));
        let mut expected = Histogram::withLabels("count", "length");
        for key in [151, 151, 72, 150, 151, 73, 151, 0, -1] {
            actual.increment(key);
            expected.increment(key);
        }
        assert!(actual.expose() == &expected);
        let copy = Histogram::copyOf(actual.expose());
        actual.increment(151);
        assert_eq!(copy.get(&151).unwrap().getValue(), 5.0);
        let key = 151;
        let mut copy = Histogram::copyOf(actual.expose());
        copy.incrementBy(key, 0.25);
        assert_eq!(actual.expose().get(&key).unwrap().getValue(), 5.25);
        actual.expose().remove(&key);
        actual.increment(key);
        assert_eq!(actual.expose().get(&key).unwrap().getValue(), 1.0);
        assert_eq!(copy.get(&key).unwrap().getValue(), 5.25);
    }

    #[test]
    fn observing_an_empty_histogram_disables_the_private_bin() {
        let mut counts = PrivateHistogram::new(Histogram::<i64>::new());
        assert!(counts.expose().isEmpty());
        counts.expose().prefillBins([0, 1]);
        let old = Histogram::copyOf(counts.expose());
        counts.increment(0);
        assert_eq!(old.get(&0).unwrap().getValue(), 1.0);
        counts.increment(0);
        assert_eq!(counts.expose().get(&0).unwrap().getValue(), 2.0);
    }

    #[test]
    fn first_bin_uses_individual_floating_point_increments() {
        let mut counts = PrivateHistogram::new(Histogram::<i64>::new());
        let limit = (1_u64 << 53) as f64;
        counts.state = super::BinState::First(0, limit);
        counts.increment(0);
        counts.increment(0);
        assert_eq!(counts.expose().get(&0).unwrap().getValue(), limit);
    }

    #[test]
    fn single_alignment_requires_a_complete_word_and_a_matching_length() {
        for op in 0..16_u32 {
            let mut bytes = ((151 << 4) | op).to_le_bytes().to_vec();
            bytes.extend_from_slice(&[1, 2, 3, 4]);
            let expected = matches!(op, 0 | 7 | 8).then_some(151);
            assert_eq!(single_match_length(&bytes, 151), expected);
            assert_eq!(single_match_length(&bytes, 150), None);
        }
        assert_eq!(single_match_length(&[0; 3], 1), None);
        assert_eq!(single_match_length(&[0; 4], 0), None);
    }
}
