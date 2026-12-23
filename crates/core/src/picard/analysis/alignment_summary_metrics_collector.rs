//! Port of `picard/analysis/AlignmentSummaryMetricsCollector.java` (owner: T11).

#![allow(non_snake_case)]
use super::{
    adapter_utility::AdapterUtility,
    alignment_summary_metrics::{AlignmentSummaryMetrics, Category},
    chimera_util::{ChimeraUtil, OrientationSet},
    metric_accumulation_level::MetricAccumulationLevel,
};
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
    Cigar, SAMReadGroupRecord, SAMRecordError, metrics::MetricsFile, reference::ReferenceSequence,
};
use ruhtsjdk::htsjdk::samtools::{CigarOperator as Op, SAMRecord, SAMTagValue};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{cell::RefCell, rc::Rc};

const MAPPING_QUALITY_THRESHOLD: i32 = 20;
const BASE_QUALITY_THRESHOLD: i8 = 20;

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
    pub(super) fn accept_borrowed(
        &mut self,
        record: &SAMRecord,
        reference: Option<&ReferenceRef>,
    ) -> JResult<()> {
        record.getReadGroup().map_err(record_error)?;
        let reference = reference.map(|s| s.borrow());
        self.accept_read(record, reference.as_deref())
    }

    fn accept_read(
        &mut self,
        record: &SAMRecord,
        reference: Option<&ReferenceSequence>,
    ) -> JResult<()> {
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
    fn acceptRecord(&mut self, args: &SAMRecordAndReference) -> JResult<()> {
        let rec=args.getSamRecord().ok_or_else(||exception("java.lang.NullPointerException",r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadPairedFlag()" because the return value of "picard.metrics.SAMRecordAndReference.getSamRecord()" is null"#))?;
        let reference = args.getReferenceSequence();
        let reference = reference.as_ref().map(|s| s.borrow());
        self.accept_read(&rec.borrow(), reference.as_deref())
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

pub struct IndividualAlignmentSummaryMetricsCollector {
    options: Rc<AlignmentOptions>,
    metrics: AlignmentSummaryMetrics,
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
    fn collectReadData(&mut self, record: &SAMRecord) -> JResult<()> {
        if record.getSupplementaryAlignmentFlag() {
            return Ok(());
        }
        let m = &mut self.metrics;
        m.TOTAL_READS += 1;
        if record.getReadFailsVendorQualityCheckFlag() {
            return Ok(());
        }
        m.PF_READS += 1;
        if Self::isNoiseRead(record)? {
            m.PF_NOISE_READS += 1;
        }
        self.readLengthHistogram
            .increment(record.getReadBases().unwrap_or_default().len() as i32);
        let cigar = record.getCigar().map_err(record_error)?;
        self.alignedReadLengthHistogram
            .increment(Self::getUnclippedBaseCount(cigar));
        if self.options.adapterUtility.isAdapter(Some(record))? {
            self.adapterReads += 1
        }
        self.numHardClipped +=
            i64::from(AlignmentSummaryMetricsCollector::getTotalCigarOperatorCount(cigar, Op::H));
        if record.getReadUnmappedFlag() {
            return Ok(());
        }
        self.numSoftClipped +=
            i64::from(AlignmentSummaryMetricsCollector::getTotalCigarOperatorCount(cigar, Op::S));
        let three = AlignmentSummaryMetricsCollector::get3PrimeSoftClippedBases(
            cigar,
            record.getReadNegativeStrandFlag(),
        );
        if three > 0 {
            self.num3PrimeSoftClippedBases += i64::from(three);
            self.numReadsWith3PrimeSoftClips += 1
        }
        if !self.options.doRefMetrics {
            return Ok(());
        }
        m.PF_READS_ALIGNED += 1;
        if record.getReadPairedFlag() && !record.getProperPairFlag().map_err(record_error)? {
            m.PF_READS_IMPROPER_PAIRS += 1;
        }
        if !record.getReadNegativeStrandFlag() {
            self.numPositiveStrand += 1
        }
        if record.getReadPairedFlag() && !record.getMateUnmappedFlag().map_err(record_error)? {
            m.READS_ALIGNED_IN_PAIRS += 1;
            let mate = record
                .getIntegerAttribute("MQ")
                .map_err(|e| record_error(e.into()))?;
            // A missing mate MQ bypasses both quality tests in the stock expression.
            if mate.is_none_or(|mq| {
                mq >= MAPPING_QUALITY_THRESHOLD
                    && record.getMappingQuality() >= MAPPING_QUALITY_THRESHOLD
            }) {
                self.chimerasDenominator += 1;
                if ChimeraUtil::isChimeric(
                    Some(record),
                    self.options.maxInsertSize,
                    Some(&self.options.expectedOrientations),
                )? {
                    self.chimeras += 1
                }
            }
        } else if record.getMappingQuality() >= MAPPING_QUALITY_THRESHOLD {
            self.chimerasDenominator += 1;
            if record
                .getAttribute("SA")
                .map_err(|e| record_error(e.into()))?
                .is_some()
            {
                self.chimeras += 1
            }
        }
        Ok(())
    }
    fn accept_read(
        &mut self,
        record: &SAMRecord,
        reference: Option<&ReferenceSequence>,
        pair: Option<&mut Self>,
    ) -> JResult<()> {
        if record.isSecondaryAlignment() {
            return Ok(());
        }
        self.collectReadData(record)?;
        let mut quality = QualityCounts::default();
        // Preserve partial updates on a malformed read. The pair collector
        // must not see the record until its first or second end succeeds.
        let result = self.collectQualityData(record, reference, &mut quality);
        self.apply_quality(&quality);
        result?;
        if let Some(pair) = pair {
            if !Rc::ptr_eq(&self.options, &pair.options) {
                return pair.accept_read(record, reference, None);
            }
            pair.collectReadData(record)?;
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
        q: &mut QualityCounts,
    ) -> JResult<()> {
        let bases = record.getReadBases().unwrap_or_default();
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
        let quals = record.getBaseQualities().unwrap_or_default();
        let mut mismatchCount = 0i64;
        let mut hqMismatchCount = 0i64;
        for block in record.getAlignmentBlocks().map_err(record_error)? {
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
        for el in record.getCigar().map_err(record_error)?.getCigarElements() {
            if matches!(el.getOperator(), Op::I | Op::D) {
                q.indels += 1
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
        &mut self.readLengthHistogram
    }
    pub fn getAlignedReadHistogram(&mut self) -> &mut Histogram<i32> {
        &mut self.alignedReadLengthHistogram
    }
}
impl PerUnitMetricCollector<SAMRecordAndReference> for IndividualAlignmentSummaryMetricsCollector {
    type File = MetricsFile<i32>;
    fn acceptRecord(&mut self, args: &SAMRecordAndReference) -> JResult<()> {
        let rec=args.getSamRecord().ok_or_else(||exception("java.lang.NullPointerException",r#"Cannot invoke "htsjdk.samtools.SAMRecord.isSecondaryAlignment()" because "record" is null"#))?;
        let record = rec.borrow();
        let reference = args.getReferenceSequence();
        let reference = reference.as_ref().map(|s| s.borrow());
        self.accept_read(&record, reference.as_deref(), None)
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
    fn addMetricsToFile(&mut self, file: Option<&mut Self::File>) -> JResult<()> {
        file.ok_or_else(missing_file)?
            .addMetric(self.metrics.to_metric_base());
        Ok(())
    }
}
