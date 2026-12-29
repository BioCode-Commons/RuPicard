//! Port of `picard/analysis/AlignmentSummaryMetricsCollector.java` (owner: T11).

#![allow(non_snake_case)]
use super::single_pass_sam_program::{Plan, Totals};
use super::{
    adapter_utility::AdapterUtility,
    alignment_summary_metrics::{AlignmentSummaryMetrics, Category},
    chimera_util::{ChimeraUtil, OrientationSet},
    metric_accumulation_level::MetricAccumulationLevel,
};
use crate::helpers::exceptions::{Outcome, error, record_error};
use crate::helpers::metric_batches::Groups;
use crate::picard::cmdline::command_line_program::NativeResult;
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
use ruhtsjdk::htsjdk::samtools::util::{CoordMath, Histogram, SequenceUtil as Seq};
use ruhtsjdk::htsjdk::samtools::{
    Cigar, SAMReadGroupRecord, metrics::MetricsFile, reference::ReferenceSequence,
};
use ruhtsjdk::htsjdk::samtools::{CigarOperator as Op, SAMRecord, SAMTag, SAMTagValue};
use rupicard_jdk::java::lang::throwable::JavaException;
use std::{cell::RefCell, rc::Rc, sync::Arc};

/// The key of the tag XN, which has no name in `SAMTag`.
const XN: i16 = i16::from_le_bytes(*b"XN");

const MAPPING_QUALITY_THRESHOLD: i32 = 20;
const BASE_QUALITY_THRESHOLD: i8 = 20;

fn histogram_error(msg: String) -> JavaException {
    error(
        if msg.starts_with("Cannot ") {
            "java.lang.NullPointerException"
        } else {
            "java.lang.IllegalArgumentException"
        },
        msg,
    )
}
fn element(slice: &[u8], index: i32) -> Result<u8, JavaException> {
    slice.get(index as usize).copied().ok_or_else(|| {
        error(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!("Index {index} out of bounds for length {}", slice.len()),
        )
    })
}
const RUN: usize = 16;
// Equivalence: EQP-ALIGNMENT-QUALITY
/// The qualities of `RUN` read bases from `k` on if these bases are the same bytes as the
/// reference from `r` on, are letters other than N, and if none of the three slices ends before.
/// `basesEqual` holds for a letter and itself. Java reads the qualities only of reads that map
/// well; for the others the caller passes the bases once more.
#[inline]
fn matching_run<'a>(
    read: &[u8],
    k: i32,
    reference: &[u8],
    r: i32,
    quals: &'a [u8],
) -> Option<&'a [u8; RUN]> {
    let k = usize::try_from(k).ok()?;
    let r = usize::try_from(r).ok()?;
    let read: &[u8; RUN] = read.get(k..)?.first_chunk()?;
    let reference: &[u8; RUN] = reference.get(r..)?.first_chunk()?;
    let quals = quals.get(k..)?.first_chunk()?;
    let called = |&base: &u8| base.is_ascii_alphabetic() & !Seq::isNoCall(base);
    let all = read.iter().fold(true, |all, base| all & called(base));
    (all && read == reference).then_some(quals)
}
#[inline]
fn count_q20(quals: &[u8; RUN]) -> u8 {
    let good = |&quality: &u8| u8::from(quality as i8 >= BASE_QUALITY_THRESHOLD);
    quals.iter().map(good).sum()
}
fn missing_file() -> JavaException {
    error(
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
pub struct AlignmentFactory(Arc<AlignmentOptions>);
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
    ) -> Outcome<Self> {
        let adapterUtility =
            AdapterUtility::from_strings(adapterSequence.iter().map(String::as_str))?;
        let mut levels = MultiLevelCollector::new(AlignmentFactory(Arc::new(AlignmentOptions {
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
        options: Arc<AlignmentOptions>,
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
    ) -> GroupAlignmentSummaryMetricsPerUnitMetricCollector {
        GroupAlignmentSummaryMetricsPerUnitMetricCollector::new(options, sample, library, readGroup)
    }
    pub fn acceptRecord(&mut self, rec: RecordRef, reference: Option<ReferenceRef>) -> Outcome<()> {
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
    ) -> Outcome<Self::Arg> {
        Ok(SAMRecordAndReferenceMultiLevelCollector::makeArg(
            record, reference,
        ))
    }
    fn makeChildCollector(
        &mut self,
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
    ) -> Outcome<Option<ChildRef<Self::Child>>> {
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
        options: Arc<AlignmentOptions>,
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
    pub(super) fn accept_read(
        &mut self,
        record: &SAMRecord,
        reference: Option<&ReferenceSequence>,
    ) -> Outcome<()> {
        if !record.getReadPairedFlag() {
            return self.unpairedCollector.accept_read(record, reference, None);
        }
        let end = if record.getFirstOfPairFlag().map_err(record_error)? {
            &mut self.firstOfPairCollector
        } else {
            &mut self.secondOfPairCollector
        };
        end.accept_read(record, reference, Some(&mut self.pairCollector))
    }
}
impl PerUnitMetricCollector<SAMRecordAndReference>
    for GroupAlignmentSummaryMetricsPerUnitMetricCollector
{
    type File = MetricsFile<i32>;
    fn acceptRecord(&mut self, args: &SAMRecordAndReference) -> Outcome<()> {
        let rec=args.getSamRecord().ok_or_else(||error("java.lang.NullPointerException",r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadPairedFlag()" because the return value of "picard.metrics.SAMRecordAndReference.getSamRecord()" is null"#))?;
        let reference = args.getReferenceSequence();
        let reference = reference.as_ref().map(|s| s.borrow());
        self.accept_read(&rec.borrow(), reference.as_deref())
    }
    fn finish(&mut self) -> Outcome<()> {
        self.unpairedCollector.finish()?;
        self.firstOfPairCollector.finish()?;
        self.secondOfPairCollector.finish()?;
        self.pairCollector.finish()
    }
    fn addMetricsToFile(&mut self, mut file: Option<&mut Self::File>) -> Outcome<()> {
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

/// What `collectQualityData` adds to a collector for one record.
///
/// Java runs that method twice for a paired record: for its end, and for the pair. It reads only
/// the record, the reference and the options, never a counter. So for collectors with the same
/// options the second run would add the same values, and these are added instead. It could not fail
/// either, because the first run has succeeded.
#[derive(Debug, Default, PartialEq)]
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

/// The integer increments of collectReadData. Each length contributes
/// one histogram increment when the corresponding getter succeeded.
#[derive(Default)]
struct ReadCounts {
    total: i64,
    pf: i64,
    noise: i64,
    aligned: i64,
    improper: i64,
    paired: i64,
    positive: i64,
    chimeras: i64,
    denominator: i64,
    adapters: i64,
    hard: i64,
    soft: i64,
    three: i64,
    length: Option<i32>,
    unclipped: Option<i32>,
}

pub(super) struct Contribution {
    end: Category,
    read: ReadCounts,
    quality: QualityCounts,
}

impl AlignmentSummaryMetricsCollector {
    // Equivalence: EQP-METRIC-BATCHES
    pub(super) fn plan(&self, reference: Option<&Arc<ReferenceSequence>>) -> Plan {
        let reference = reference.cloned();
        let options = self.levels.factory.0.clone();
        Plan::new(
            move || {
                let counter = IndividualAlignmentSummaryMetricsCollector::new(
                    options,
                    Category::UNPAIRED,
                    None,
                    None,
                    None,
                );
                Ok((Groups::new(), counter))
            },
            move |(groups, counter), record| {
                if record.isSecondaryOrSupplementary() {
                    return Ok(());
                }
                let row = groups.for_read(record, Vec::new)?;
                let end = if !record.getReadPairedFlag() {
                    Category::UNPAIRED
                } else if record.getFirstOfPairFlag().map_err(record_error)? {
                    Category::FIRST_OF_PAIR
                } else {
                    Category::SECOND_OF_PAIR
                };
                let mut read = ReadCounts::default();
                counter.collectReadData(record, &mut read)?;
                let mut quality = QualityCounts::default();
                counter.collectQualityData(record, reference.as_deref(), &mut quality)?;
                row.push(Contribution { end, read, quality });
                Ok(())
            },
            |(groups, _)| Totals::Alignment(groups),
        )
    }

    // Equivalence: EQP-METRIC-BATCHES
    pub(super) fn merge(&mut self, counts: Groups<Vec<Contribution>>) -> NativeResult<()> {
        for (group, row) in counts.rows {
            self.levels.accept_group(group.as_ref(), |unit| {
                for contribution in &row {
                    let apply = |to: &mut IndividualAlignmentSummaryMetricsCollector| {
                        to.apply_read::<true>(&contribution.read);
                        to.apply_quality::<true>(&contribution.quality);
                    };
                    match contribution.end {
                        Category::UNPAIRED => apply(&mut unit.unpairedCollector),
                        Category::FIRST_OF_PAIR => apply(&mut unit.firstOfPairCollector),
                        Category::SECOND_OF_PAIR => apply(&mut unit.secondOfPairCollector),
                        Category::PAIR => unreachable!(),
                    }
                    if contribution.end != Category::UNPAIRED {
                        apply(&mut unit.pairCollector);
                    }
                }
                Ok(())
            })?;
        }
        Ok(())
    }
}

/// Small integer keys dominate the five histograms. Cache their unit
/// increments on the owner only, bounded independently of read lengths.
/// The Java histograms are populated before any query.
#[derive(Default)]
struct Bins(Vec<f64>);
impl Bins {
    #[inline]
    // Equivalence: EQP-METRIC-BATCHES
    fn increment<K: ruhtsjdk::htsjdk::samtools::util::HistogramKey + TryInto<usize> + Copy>(
        &mut self,
        h: &mut Histogram<K>,
        key: K,
    ) {
        if let Ok(i) = key.try_into()
            && i < 256
        {
            if i >= self.0.len() {
                self.0.resize(i + 1, 0.0);
            }
            self.0[i] += 1.0;
        } else {
            h.increment(key);
        }
    }
    // Equivalence: EQP-METRIC-BATCHES
    fn flush<K: ruhtsjdk::htsjdk::samtools::util::HistogramKey + From<i32> + Copy>(
        &mut self,
        h: &mut Histogram<K>,
    ) {
        for (i, count) in self.0.drain(..).enumerate() {
            if count != 0.0 {
                let key = K::from(i as i32);
                // Repeated +1.0 stops advancing at 2^53.
                let old = h.get(&key).map_or(0.0, |b| b.getValue());
                h.incrementBy(key, count.min((1u64 << 53) as f64 - old));
            }
        }
    }
}

pub struct IndividualAlignmentSummaryMetricsCollector {
    options: Arc<AlignmentOptions>,
    metrics: AlignmentSummaryMetrics,
    pending: [Bins; 5],
    readLengthHistogram: Histogram<i32>,
    alignedReadLengthHistogram: Histogram<i32>,
    mismatchHistogram: Histogram<i64>,
    hqMismatchHistogram: Histogram<i64>,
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
        options: Arc<AlignmentOptions>,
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
            pending: Default::default(),
            readLengthHistogram: Histogram::withLabels("count", "readLength"),
            alignedReadLengthHistogram: Histogram::withLabels("count", "alignedReadLength"),
            mismatchHistogram: Histogram::new(),
            hqMismatchHistogram: Histogram::new(),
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
    fn collectReadData(&self, record: &SAMRecord, c: &mut ReadCounts) -> Outcome<()> {
        if record.getSupplementaryAlignmentFlag() {
            return Ok(());
        }
        c.total += 1;
        if record.getReadFailsVendorQualityCheckFlag() {
            return Ok(());
        }
        c.pf += 1;
        if Self::isNoiseRead(record)? {
            c.noise += 1;
        }
        c.length = Some(
            record
                .tryGetReadBases()
                .map_err(record_error)?
                .unwrap_or_default()
                .len() as i32,
        );
        let cigar = record.getCigar().map_err(record_error)?;
        c.unclipped = Some(Self::getUnclippedBaseCount(cigar));
        if self.options.adapterUtility.isAdapter(Some(record))? {
            c.adapters += 1
        }
        c.hard +=
            i64::from(AlignmentSummaryMetricsCollector::getTotalCigarOperatorCount(cigar, Op::H));
        if record.getReadUnmappedFlag() {
            return Ok(());
        }
        c.soft +=
            i64::from(AlignmentSummaryMetricsCollector::getTotalCigarOperatorCount(cigar, Op::S));
        let three = AlignmentSummaryMetricsCollector::get3PrimeSoftClippedBases(
            cigar,
            record.getReadNegativeStrandFlag(),
        );
        if three > 0 {
            c.three += i64::from(three);
        }
        if !self.options.doRefMetrics {
            return Ok(());
        }
        c.aligned += 1;
        if record.getReadPairedFlag() && !record.getProperPairFlag().map_err(record_error)? {
            c.improper += 1;
        }
        if !record.getReadNegativeStrandFlag() {
            c.positive += 1
        }
        if record.getReadPairedFlag() && !record.getMateUnmappedFlag().map_err(record_error)? {
            c.paired += 1;
            let mate = record
                .getIntegerAttribute(SAMTag::MQ)
                .map_err(|e| record_error(e.into()))?;
            // A missing mate MQ bypasses both quality tests in the stock expression.
            if mate.is_none_or(|mq| {
                mq >= MAPPING_QUALITY_THRESHOLD
                    && record.getMappingQuality() >= MAPPING_QUALITY_THRESHOLD
            }) {
                c.denominator += 1;
                if ChimeraUtil::isChimeric(
                    Some(record),
                    self.options.maxInsertSize,
                    Some(&self.options.expectedOrientations),
                )? {
                    c.chimeras += 1
                }
            }
        } else if record.getMappingQuality() >= MAPPING_QUALITY_THRESHOLD {
            c.denominator += 1;
            if record
                .getAttribute(SAMTag::SA)
                .map_err(|e| record_error(e.into()))?
                .is_some()
            {
                c.chimeras += 1
            }
        }
        Ok(())
    }
    fn apply_read<const BATCH: bool>(&mut self, c: &ReadCounts) {
        let m = &mut self.metrics;
        m.TOTAL_READS += c.total;
        m.PF_READS_ALIGNED += c.aligned;
        m.PF_READS_IMPROPER_PAIRS += c.improper;
        m.PF_READS += c.pf;
        m.PF_NOISE_READS += c.noise;
        m.READS_ALIGNED_IN_PAIRS += c.paired;
        self.adapterReads += c.adapters;
        self.numHardClipped += c.hard;
        self.numSoftClipped += c.soft;
        self.num3PrimeSoftClippedBases += c.three;
        self.numPositiveStrand += c.positive;
        self.chimerasDenominator += c.denominator;
        self.chimeras += c.chimeras;
        self.numReadsWith3PrimeSoftClips += i64::from(c.three > 0);
        if let Some(n) = c.length {
            if BATCH {
                self.pending[0].increment(&mut self.readLengthHistogram, n);
            } else {
                self.readLengthHistogram.increment(n);
            }
        }
        if let Some(n) = c.unclipped {
            if BATCH {
                self.pending[1].increment(&mut self.alignedReadLengthHistogram, n);
            } else {
                self.alignedReadLengthHistogram.increment(n);
            }
        }
    }
    fn accept_read(
        &mut self,
        record: &SAMRecord,
        reference: Option<&ReferenceSequence>,
        pair: Option<&mut Self>,
    ) -> Outcome<()> {
        if record.isSecondaryAlignment() {
            return Ok(());
        }
        let mut read = ReadCounts::default();
        let result = self.collectReadData(record, &mut read);
        self.apply_read::<false>(&read);
        result?;
        let mut quality = QualityCounts::default();
        // Preserve partial updates on a malformed read. The pair collector
        // must not see the record until its first or second end succeeds.
        let result = self.collectQualityData(record, reference, &mut quality);
        self.apply_quality::<false>(&quality);
        result?;
        if let Some(pair) = pair {
            if !Arc::ptr_eq(&self.options, &pair.options) {
                return pair.accept_read(record, reference, None);
            }
            pair.apply_read::<false>(&read);
            pair.apply_quality::<false>(&quality);
        }
        Ok(())
    }

    fn apply_quality<const BATCH: bool>(&mut self, q: &QualityCounts) {
        let m = &mut self.metrics;
        m.PF_HQ_ALIGNED_READS += q.hq_reads;
        m.PF_ALIGNED_BASES += q.aligned;
        m.PF_HQ_ALIGNED_BASES += q.hq_aligned;
        m.PF_HQ_ALIGNED_Q20_BASES += q.q20;
        self.nonBisulfiteAlignedBases += q.non_bisulfite;
        self.hqNonBisulfiteAlignedBases += q.hq_non_bisulfite;
        for &cycle in &q.bad_cycles {
            if BATCH {
                self.pending[2].increment(&mut self.badCycleHistogram, cycle);
            } else {
                self.badCycleHistogram.increment(cycle);
            }
        }
        if let Some((all, hq)) = q.mismatches {
            if BATCH {
                self.pending[3].increment(&mut self.mismatchHistogram, all);
            } else {
                self.mismatchHistogram.increment(all);
            }
            if BATCH {
                self.pending[4].increment(&mut self.hqMismatchHistogram, hq);
            } else {
                self.hqMismatchHistogram.increment(hq);
            }
        }
        self.indels += q.indels;
    }

    // Equivalence: EQP-ALIGNMENT-QUALITY
    fn collectQualityData(
        &self,
        record: &SAMRecord,
        reference: Option<&ReferenceSequence>,
        q: &mut QualityCounts,
    ) -> Outcome<()> {
        let bases = record
            .tryGetReadBases()
            .map_err(record_error)?
            .unwrap_or_default();
        let reverse = record.getReadNegativeStrandFlag();
        let cycle = |i| CoordMath::getCycle(reverse, bases.len() as i32, i);
        if record.getReadUnmappedFlag()
            || record.getReadFailsVendorQualityCheckFlag()
            || !self.options.doRefMetrics
        {
            for (i, &base) in bases.iter().enumerate() {
                if Seq::isNoCall(base) {
                    q.bad_cycles.push(cycle(i as i32));
                }
            }
            return Ok(());
        }
        let hq = Self::isHighQualityMapping(record);
        if hq && !record.getSupplementaryAlignmentFlag() {
            q.hq_reads += 1
        }
        let seq = reference.map(ReferenceSequence::getBases);
        let len = seq.map_or(i32::MAX, |s| s.len() as i32);
        let quals = record
            .tryGetBaseQualities()
            .map_err(record_error)?
            .unwrap_or_default();
        let mut mismatchCount = 0i64;
        let mut hqMismatchCount = 0i64;
        for block in record.getAlignmentBlocks().map_err(record_error)? {
            let start = block.getReadStart().wrapping_sub(1);
            let pos = block.getReferenceStart().wrapping_sub(1);
            // Without a reference no base is a mismatch or a bisulfite conversion. If the
            // conditions below hold, the loop would make `width` steps, none of its array accesses
            // would fail, and it would add these sums and the same cycles in the same order. If
            // one does not hold, the loop itself runs, with its updates before a failure.
            let width = block.getLength();
            if seq.is_none()
                && start >= 0
                && width >= 0
                && pos.checked_add(width).is_some()
                && let Some(end) = start.checked_add(width)
                && let Some(read) = bases.get(start as usize..end as usize)
                && (!hq || end as usize <= quals.len())
            {
                let size = i64::from(width);
                q.aligned += size;
                q.non_bisulfite += size;
                if hq {
                    q.hq_aligned += size;
                    q.hq_non_bisulfite += size;
                    q.q20 += quals[start as usize..end as usize]
                        .iter()
                        .map(|&v| i64::from(v as i8 >= BASE_QUALITY_THRESHOLD))
                        .sum::<i64>();
                }
                for (i, &base) in read.iter().enumerate() {
                    if Seq::isNoCall(base) {
                        q.bad_cycles.push(cycle(i as i32));
                    }
                }
                continue;
            }
            let mut next = 0;
            while next < width {
                let i = next;
                let r = pos.wrapping_add(i);
                if r >= len {
                    break;
                }
                let k = start.wrapping_add(i);
                // A run of called bases that equal the reference has no mismatch, no conversion
                // and no bad cycle. The loop then only adds these sums.
                if let Some(seq) = seq
                    && width - i >= RUN as i32
                    && !self.options.isBisulfiteSequenced
                    && let Some(quals) =
                        matching_run(bases, k, seq, r, if hq { quals } else { bases })
                {
                    let size = RUN as i64;
                    q.aligned += size;
                    q.non_bisulfite += size;
                    if hq {
                        q.hq_aligned += size;
                        q.hq_non_bisulfite += size;
                        q.q20 += i64::from(count_q20(quals));
                    }
                    next += RUN as i32;
                    continue;
                }
                next += 1;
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
        for el in record.getCigar().map_err(record_error)?.getCigarElements() {
            if matches!(el.getOperator(), Op::I | Op::D) {
                q.indels += 1
            }
        }
        Ok(())
    }
    fn isNoiseRead(record: &SAMRecord) -> Outcome<bool> {
        Ok(matches!(
            record
                .getAttribute(XN)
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
        &mut self.readLengthHistogram
    }
    pub fn getAlignedReadHistogram(&mut self) -> &mut Histogram<i32> {
        &mut self.alignedReadLengthHistogram
    }
}
impl PerUnitMetricCollector<SAMRecordAndReference> for IndividualAlignmentSummaryMetricsCollector {
    type File = MetricsFile<i32>;
    fn acceptRecord(&mut self, args: &SAMRecordAndReference) -> Outcome<()> {
        let rec=args.getSamRecord().ok_or_else(||error("java.lang.NullPointerException",r#"Cannot invoke "htsjdk.samtools.SAMRecord.isSecondaryAlignment()" because "record" is null"#))?;
        let record = rec.borrow();
        let reference = args.getReferenceSequence();
        let reference = reference.as_ref().map(|s| s.borrow());
        self.accept_read(&record, reference.as_deref(), None)
    }
    fn finish(&mut self) -> Outcome<()> {
        self.pending[0].flush(&mut self.readLengthHistogram);
        self.pending[1].flush(&mut self.alignedReadLengthHistogram);
        self.pending[2].flush(&mut self.badCycleHistogram);
        self.pending[3].flush(&mut self.mismatchHistogram);
        self.pending[4].flush(&mut self.hqMismatchHistogram);
        let m = &mut self.metrics;
        if m.PF_READS <= 0 {
            if m.TOTAL_READS > 0 {
                return Err(
                    error("picard.PicardException", "Input file contains no PF_READS.").into(),
                );
            }
            return Ok(());
        }
        m.PCT_PF_READS = m.PF_READS as f64 / m.TOTAL_READS as f64;
        m.PCT_ADAPTER = self.adapterReads as f64 / m.PF_READS as f64;
        let h = &self.readLengthHistogram;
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
                .getMean()
                .map_err(histogram_error)?;
            m.STRAND_BALANCE = divide(self.numPositiveStrand as f64, m.PF_READS_ALIGNED as f64);
            m.PCT_CHIMERAS = divide(self.chimeras as f64, self.chimerasDenominator as f64);
            m.PF_INDEL_RATE = divide(self.indels as f64, m.PF_ALIGNED_BASES as f64);
            m.PF_MISMATCH_RATE = divide(
                self.mismatchHistogram.getSum().map_err(histogram_error)?,
                self.nonBisulfiteAlignedBases as f64,
            );
            m.PF_HQ_ERROR_RATE = divide(
                self.hqMismatchHistogram.getSum().map_err(histogram_error)?,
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
                .getMedian()
                .map_err(histogram_error)?;
        }
        Ok(())
    }
    fn addMetricsToFile(&mut self, file: Option<&mut Self::File>) -> Outcome<()> {
        file.ok_or_else(missing_file)?
            .addMetric(self.metrics.to_metric_base());
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn batch_bins_preserve_unit_increments_at_the_precision_limit() {
        let mut bins = Bins::default();
        let mut direct = Histogram::new();
        let mut staged = Histogram::new();
        for key in [-1, 0, 10, 255, 256, 4096] {
            let n = (1u64 << 53) as f64 - 3.0;
            direct.incrementBy(key, n);
            staged.incrementBy(key, n);
            for _ in 0..9 {
                direct.increment(key);
                bins.increment(&mut staged, key);
            }
        }
        assert!(bins.0.len() <= 256);
        bins.flush(&mut staged);
        assert!(staged == direct);
    }

    /// The loop of Java's `collectQualityData` for a mapped read with a reference, and whether it
    /// ends without a failure.
    fn java_loop(record: &SAMRecord, reference: &[u8], bisulfite: bool) -> (QualityCounts, bool) {
        let mut q = QualityCounts::default();
        let (bases, quals) = (
            record.tryGetReadBases().unwrap().unwrap(),
            record.tryGetBaseQualities().unwrap().unwrap(),
        );
        let reverse = record.getReadNegativeStrandFlag();
        let hq = record.getMappingQuality() >= MAPPING_QUALITY_THRESHOLD;
        q.hq_reads = i64::from(hq);
        let (mut all, mut good) = (0, 0);
        for block in record.getAlignmentBlocks().unwrap() {
            for i in 0..block.getLength() {
                let k = (block.getReadStart() - 1 + i) as usize;
                let Some(&base) = reference.get((block.getReferenceStart() - 1 + i) as usize)
                else {
                    break;
                };
                let Some(&read) = bases.get(k) else {
                    return (q, false);
                };
                let differs = !Seq::basesEqual(read, base);
                let converted = bisulfite && {
                    let Some(&other) = reference.get(k) else {
                        return (q, false);
                    };
                    Seq::bisulfiteBasesEqualOnStrand(reverse, read, other)
                };
                let mismatch = differs && !converted;
                q.aligned += 1;
                q.non_bisulfite += i64::from(!(differs && converted));
                all += i64::from(mismatch);
                if hq {
                    q.hq_aligned += 1;
                    q.hq_non_bisulfite += i64::from(!(differs && converted));
                    let Some(&quality) = quals.get(k) else {
                        return (q, false);
                    };
                    q.q20 += i64::from(quality as i8 >= BASE_QUALITY_THRESHOLD);
                    good += i64::from(mismatch);
                }
                if mismatch || Seq::isNoCall(read) {
                    q.bad_cycles
                        .push(CoordMath::getCycle(reverse, bases.len() as i32, i));
                }
            }
        }
        q.mismatches = Some((all, good));
        q.indels = record
            .tryGetCigarString()
            .unwrap()
            .unwrap()
            .matches(['I', 'D'])
            .count() as i64;
        (q, true)
    }

    #[test]
    fn runs_of_equal_bases_count_like_single_ones() {
        let mut seed = 5_u32;
        let mut random = |n: usize| {
            seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (seed >> 8) as usize % n
        };
        let mut failures = 0;
        for round in 0..4000 {
            let bisulfite = round % 4 == 0;
            let options = Arc::new(AlignmentOptions {
                doRefMetrics: true,
                adapterUtility: AdapterUtility::from_strings([]).unwrap(),
                maxInsertSize: 0,
                expectedOrientations: OrientationSet::default(),
                isBisulfiteSequenced: bisulfite,
            });
            let alphabet = b"ACGTACGTACGTacgtNn.R=";
            let reference: Vec<u8> = (0..200)
                .map(|_| alphabet[random([4, 12, 21][round % 3])])
                .collect();
            let start = random(130);
            let (head, gap, tail) = (1 + random(40), 1 + random(4), 1 + random(40));
            let mut bases = reference[start..start + head].to_vec();
            let cigar = if round % 2 == 0 {
                bases.extend(std::iter::repeat_n(b'A', gap));
                bases.extend(reference[start + head..].iter().take(tail));
                format!("{head}M{gap}I{tail}M")
            } else {
                bases.extend(reference[start + head + gap..].iter().take(tail));
                format!("{head}M{gap}D{tail}M")
            };
            // Some reads reach beyond the reference.
            bases.resize(head + tail + if round % 2 == 0 { gap } else { 0 }, b'C');
            for base in &mut bases {
                if random(25) == 0 {
                    *base = alphabet[random(alphabet.len())];
                }
            }
            // Some have fewer bases or qualities than the CIGAR says, and the loop fails.
            if random(12) == 0 {
                bases.truncate(random(bases.len()));
            }
            let mut record = SAMRecord::new(None);
            let mut quals: Vec<u8> = bases.iter().map(|_| random(256) as u8).collect();
            if random(12) == 0 {
                quals.truncate(random(quals.len() + 1));
            }
            record.setFlags(16 * random(2) as i32);
            record.setReadBases(bases);
            record.setBaseQualities(quals);
            record.setAlignmentStart(start as i32 + 1 + 60 * i32::from(round % 7 == 0));
            record.setCigarString(cigar.as_str());
            record.setMappingQuality(10 + 20 * random(2) as i32);
            let sequence = ReferenceSequence::new("chr", 0, reference.clone());
            let collector = IndividualAlignmentSummaryMetricsCollector::new(
                options,
                Category::UNPAIRED,
                None,
                None,
                None,
            );
            let mut actual = QualityCounts::default();
            let result = collector.collectQualityData(&record, Some(&sequence), &mut actual);
            let expected = java_loop(&record, &reference, bisulfite);
            assert_eq!((actual, result.is_ok()), expected, "{cigar}");
            failures += usize::from(result.is_err());
        }
        assert!(failures > 100, "{failures}");
    }

    /// Without a reference whole blocks are counted at once.
    #[test]
    fn blocks_without_a_reference_count_like_single_bases() {
        let options = Arc::new(AlignmentOptions {
            doRefMetrics: true,
            adapterUtility: AdapterUtility::from_strings([]).unwrap(),
            maxInsertSize: 0,
            expectedOrientations: OrientationSet::default(),
            isBisulfiteSequenced: false,
        });
        let collector = IndividualAlignmentSummaryMetricsCollector::new(
            options,
            Category::UNPAIRED,
            None,
            None,
            None,
        );
        let quals: Vec<_> = (0_u8..=255).cycle().take(769).collect();
        let symbols = b"=ACMGRSVTWYHKDBN";
        for len in [1, 2, 3, 6, 254, 255, 256, 511, 768, 769] {
            let bases: Vec<_> = symbols.iter().copied().cycle().take(len).collect();
            for (high, reverse) in [(false, false), (false, true), (true, false), (true, true)] {
                let mut record = SAMRecord::new(None);
                record.setFlags(16 * i32::from(reverse));
                record.setReadBases(bases.clone());
                record.setBaseQualities(quals[..len].to_vec());
                record.setAlignmentStart(1);
                record.setCigarString(format!("{len}M").as_str());
                record.setMappingQuality(if high { 20 } else { 19 });
                let mut q = QualityCounts::default();
                collector.collectQualityData(&record, None, &mut q).unwrap();
                let (n, hq) = (len as i64, if high { len as i64 } else { 0 });
                assert_eq!((q.aligned, q.non_bisulfite), (n, n));
                assert_eq!((q.hq_aligned, q.hq_non_bisulfite), (hq, hq));
                let good = quals[..len]
                    .iter()
                    .filter(|&&v| high && v as i8 >= BASE_QUALITY_THRESHOLD);
                assert_eq!(q.q20, good.count() as i64);
                let bad = bases.iter().enumerate().filter(|(_, b)| **b == b'N');
                let cycles: Vec<_> = bad
                    .map(|(i, _)| if reverse { len - i } else { i + 1 } as i32)
                    .collect();
                assert_eq!(q.bad_cycles, cycles);
            }
        }
    }
}
