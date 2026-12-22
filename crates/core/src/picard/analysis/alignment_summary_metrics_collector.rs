//! Port of `picard/analysis/AlignmentSummaryMetricsCollector.java` (owner: T11).

#![allow(non_snake_case)]
// Settings, Group and their transport adapter are private to CollectMultipleMetrics.
use super::collect_alignment_summary_metrics::CLASS;
use super::single_pass_sam_program::boolean;
use crate::helpers::hts_metrics2::{Labels, Report, pair_error};
use crate::helpers::hts_records::field;
use crate::picard::cmdline::command_line_program::Clp;
use crate::picard::picard_exception::{picard_exception, throwable};
use ruhtsjdk::htsjdk::samtools::util::{CoordMath, Histogram, SequenceUtil as Seq};
use ruhtsjdk::htsjdk::samtools::{
    CigarOperator as Op, SAMRecord, SAMTagValue, SamPairError, SamPairUtil,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime;

pub(super) struct Settings {
    pub align: bool,
    bisulfite: bool,
    max_insert: i32,
    orientations: Vec<String>,
    adapters: Vec<Vec<u8>>,
}

impl Settings {
    pub fn new<T: Transport>(clp: &mut Clp<'_, T>) -> Result<Self, Fault> {
        let Value::Int(max_insert) = field(clp, CLASS, "MAX_INSERT_SIZE")? else {
            return Err(Fault::Internal("missing MAX_INSERT_SIZE".into()));
        };
        let Value::List(expected) = field(clp, CLASS, "EXPECTED_PAIR_ORIENTATIONS")? else {
            return Err(Fault::Internal("missing orientations".into()));
        };
        let mut orientations = vec![];
        for v in expected {
            let Value::Enum { name, .. } = v else {
                return Err(Fault::Internal("invalid orientation".into()));
            };
            orientations.push(name.to_string_lossy());
        }
        let Value::List(seqs) = field(clp, CLASS, "ADAPTER_SEQUENCE")? else {
            return Err(Fault::Internal("missing adapters".into()));
        };
        let mut adapters = vec![];
        for v in seqs {
            let Value::Str(s) = v else {
                return Err(Fault::Internal("invalid adapter".into()));
            };
            let s = s.to_string_lossy().to_ascii_uppercase();
            for kmer in s.as_bytes().windows(16) {
                if kmer.iter().filter(|&&b| b == b'N').count() <= 1 {
                    adapters.push(kmer.to_vec());
                    adapters.push(kmer.iter().rev().map(|&b| Seq::complement(b)).collect());
                }
            }
        }
        Ok(Self {
            align: boolean(clp, CLASS, "COLLECT_ALIGNMENT_INFORMATION")?,
            bisulfite: boolean(clp, CLASS, "IS_BISULFITE_SEQUENCED")?,
            max_insert,
            orientations,
            adapters,
        })
    }

    fn adapter(&self, r: &SAMRecord, bases: &[u8]) -> bool {
        if bases.len() < 16 || (!r.getReadUnmappedFlag() && r.getMappingQuality() != 0) {
            return false;
        }
        let reverse = !r.getReadUnmappedFlag() && r.getReadNegativeStrandFlag();
        self.adapters.iter().any(|kmer| {
            kmer.iter()
                .enumerate()
                .filter(|&(i, b)| {
                    let read = if reverse {
                        Seq::complement(bases[bases.len() - 1 - i])
                    } else {
                        bases[i]
                    };
                    !Seq::basesEqual(read, *b)
                })
                .take(2)
                .count()
                <= 1
        })
    }

    fn read_data(&self, r: &SAMRecord, bases: &[u8]) -> Result<Data, SamPairError> {
        let mut d = Data {
            category: if !r.getReadPairedFlag() {
                0
            } else if r.getFirstOfPairFlag()? {
                1
            } else {
                2
            },
            ..Data::default()
        };
        if r.getReadFailsVendorQualityCheckFlag() {
            return Ok(d);
        }
        d.pf = true;
        d.length = bases.len() as i32;
        d.noise = matches!(r.getAttribute("XN")?, Some(SAMTagValue::Integer(1)));
        let cigar = r.getCigar()?.getCigarElements();
        let mut seen = false;
        for i in 0..cigar.len() {
            let el = cigar[if r.getReadNegativeStrandFlag() {
                cigar.len() - 1 - i
            } else {
                i
            }];
            let op = el.getOperator();
            let n = el.getLength();
            if !op.isClipping() {
                seen = true;
                if op.consumesReadBases() {
                    d.unclipped = d.unclipped.wrapping_add(n);
                }
            }
            match op {
                Op::H => d.hard = d.hard.wrapping_add(n),
                Op::S if !r.getReadUnmappedFlag() => {
                    d.soft = d.soft.wrapping_add(n);
                    if seen {
                        d.three = d.three.wrapping_add(n);
                    }
                }
                Op::I | Op::D => d.indels += 1,
                _ => (),
            }
        }
        d.adapter = self.adapter(r, bases);
        if !self.align || r.getReadUnmappedFlag() {
            return Ok(d);
        }
        d.mapped = true;
        d.hq = r.getMappingQuality() >= 20;
        d.positive = !r.getReadNegativeStrandFlag();
        d.improper = r.getReadPairedFlag() && !r.getProperPairFlag()?;
        d.paired = r.getReadPairedFlag() && !r.getMateUnmappedFlag()?;
        if d.paired {
            let mq = r.getIntegerAttribute("MQ")?;
            d.chimera_test = mq.is_none_or(|q| q >= 20 && d.hq);
            if d.chimera_test {
                d.chimera = r.getInferredInsertSize().wrapping_abs() > self.max_insert
                    || r.getReferenceIndex()? != r.getMateReferenceIndex()?
                    || {
                        let orientation = SamPairUtil::getPairOrientation(r)?.name();
                        !self.orientations.iter().any(|v| v == orientation)
                    }
                    || r.hasAttribute("SA")?;
            }
        } else if d.hq {
            d.chimera_test = true;
            d.chimera = r.hasAttribute("SA")?;
        }
        Ok(d)
    }

    pub fn measure<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        r: &SAMRecord,
        reference: Option<&[u8]>,
    ) -> Result<Data, Fault> {
        let bases = r.getReadBases().unwrap_or_default();
        let mut d = self.read_data(r, bases).map_err(|e| pair_error(ch, e))?;
        let reverse = r.getReadNegativeStrandFlag();
        let cycle = |i| CoordMath::getCycle(reverse, bases.len() as i32, i);
        if !d.mapped {
            for (i, &b) in bases.iter().enumerate() {
                if Seq::isNoCall(b) {
                    d.bad.push(cycle(i as i32));
                }
            }
            return Ok(d);
        }
        let quals = r.getBaseQualities().unwrap_or_default();
        let blocks = r
            .getAlignmentBlocks()
            .map_err(|e| pair_error(ch, e.into()))?;
        for block in blocks {
            let start = block.getReadStart().wrapping_sub(1);
            let pos = block.getReferenceStart().wrapping_sub(1);
            // Without a reference there can be no mismatch or conversion.
            // For a complete block, count quality and no-call cycles in
            // separate contiguous scans. On a short array keep the original
            // interleaved access order so the first bounds error wins.
            let n = block.getLength() as usize;
            if reference.is_none()
                && let Some(seq) = bases.get(start as usize..).and_then(|s| s.get(..n))
                && let Some(scores) = if d.hq {
                    quals.get(start as usize..).and_then(|s| s.get(..n))
                } else {
                    Some(&[][..])
                }
            {
                d.bases += n as i64;
                d.non_bisulfite += n as i64;
                d.q20 += scores.iter().filter(|&&q| q as i8 >= 20).count() as i64;
                for (i, &b) in seq.iter().enumerate() {
                    if Seq::isNoCall(b) {
                        d.bad.push(cycle(i as i32));
                    }
                }
                continue;
            }
            for i in 0..block.getLength() {
                let k = start.wrapping_add(i);
                let j = pos.wrapping_add(i);
                if reference.is_some_and(|seq| j >= seq.len() as i32) {
                    break;
                }
                let mut mismatch = false;
                let mut converted = false;
                if let Some(seq) = reference {
                    let b = base(ch, bases, k)?;
                    mismatch = !Seq::basesEqual(b, base(ch, seq, j)?);
                    // Stock checks bisulfite conversion at the read offset.
                    if self.bisulfite
                        && Seq::bisulfiteBasesEqualOnStrand(reverse, b, base(ch, seq, k)?)
                    {
                        converted = mismatch;
                        mismatch = false;
                    }
                }
                d.mismatches += i64::from(mismatch);
                d.bases += 1;
                d.non_bisulfite += i64::from(!converted);
                if d.hq && base(ch, quals, k)? as i8 >= 20 {
                    d.q20 += 1;
                }
                // The bad-cycle position restarts in each alignment block.
                if mismatch || Seq::isNoCall(base(ch, bases, k)?) {
                    d.bad.push(cycle(i));
                }
            }
        }
        Ok(d)
    }
}

fn base<T: Transport>(ch: &mut Channel<T>, seq: &[u8], i: i32) -> Result<u8, Fault> {
    if let Some(b) = seq.get(i as usize) {
        return Ok(*b);
    }
    let msg = runtime::format(
        ch,
        "Index %d out of bounds for length %d",
        &[Value::Int(i), Value::Long(seq.len() as i64)],
    )?;
    Err(throwable(
        ch,
        "java.lang.ArrayIndexOutOfBoundsException",
        Some(&msg),
        None,
    ))
}

#[derive(Default)]
pub(super) struct Data {
    category: usize,
    pf: bool,
    noise: bool,
    adapter: bool,
    length: i32,
    unclipped: i32,
    hard: i32,
    soft: i32,
    three: i32,
    mapped: bool,
    positive: bool,
    paired: bool,
    improper: bool,
    chimera_test: bool,
    chimera: bool,
    hq: bool,
    bases: i64,
    q20: i64,
    indels: i64,
    mismatches: i64,
    non_bisulfite: i64,
    bad: Vec<i32>,
}

#[derive(Default)]
struct Counts {
    total: i64,
    pf: i64,
    noise: i64,
    adapter: i64,
    hard: i64,
    soft: i64,
    three: i64,
    three_reads: i64,
    mapped: i64,
    positive: i64,
    paired: i64,
    improper: i64,
    chimera_test: i64,
    chimera: i64,
    hq: i64,
    bases: i64,
    hq_bases: i64,
    q20: i64,
    indels: i64,
    non_bisulfite: i64,
    hq_non_bisulfite: i64,
    mismatches: Histogram<i64>,
    hq_mismatches: Histogram<i64>,
    bad: Histogram<i32>,
    length: Histogram<i32>,
    aligned: Histogram<i32>,
}

impl Counts {
    fn add(&mut self, d: &Data) {
        self.total = self.total.wrapping_add(1);
        for i in &d.bad {
            self.bad.increment(*i);
        }
        if !d.pf {
            return;
        }
        self.pf = self.pf.wrapping_add(1);
        self.noise = self.noise.wrapping_add(i64::from(d.noise));
        self.adapter = self.adapter.wrapping_add(i64::from(d.adapter));
        self.length.increment(d.length);
        self.aligned.increment(d.unclipped);
        self.hard = self.hard.wrapping_add(i64::from(d.hard));
        self.soft = self.soft.wrapping_add(i64::from(d.soft));
        self.three = self.three.wrapping_add(i64::from(d.three));
        self.three_reads = self.three_reads.wrapping_add(i64::from(d.three > 0));
        if !d.mapped {
            return;
        }
        self.mapped = self.mapped.wrapping_add(1);
        self.improper = self.improper.wrapping_add(i64::from(d.improper));
        self.positive = self.positive.wrapping_add(i64::from(d.positive));
        self.paired = self.paired.wrapping_add(i64::from(d.paired));
        self.chimera_test = self.chimera_test.wrapping_add(i64::from(d.chimera_test));
        self.chimera = self.chimera.wrapping_add(i64::from(d.chimera));
        self.bases = self.bases.wrapping_add(d.bases);
        self.indels = self.indels.wrapping_add(d.indels);
        self.non_bisulfite = self.non_bisulfite.wrapping_add(d.non_bisulfite);
        self.mismatches.increment(d.mismatches);
        self.hq_mismatches
            .increment(if d.hq { d.mismatches } else { 0 });
        if d.hq {
            self.hq = self.hq.wrapping_add(1);
            self.hq_bases = self.hq_bases.wrapping_add(d.bases);
            self.q20 = self.q20.wrapping_add(d.q20);
            self.hq_non_bisulfite = self.hq_non_bisulfite.wrapping_add(d.non_bisulfite);
        }
    }
    fn bad_cycles(&self) -> i64 {
        self.bad
            .values()
            .filter(|b| b.getValue() / self.total as f64 >= 0.8)
            .count() as i64
    }
    fn row(
        &self,
        category: &str,
        bad: i64,
        names: &Labels,
        align: bool,
    ) -> Result<Vec<Value>, String> {
        let l = Value::Long;
        let d = Value::double;
        let has = self.pf > 0;
        let ratio = |n: f64, den: f64| d(if den.abs() > 0.000001 { n / den } else { 0. });
        let div = |n: i64, den: i64| ratio(n as f64, den as f64);
        let stat = |s: Result<f64, String>| if has { s.map(d) } else { Ok(d(0.)) };
        let total = if align { self.length.getSum()? } else { 0. };
        let mut row = vec![
            Value::str(category),
            l(self.total),
            l(self.pf),
            div(self.pf, self.total),
            l(self.noise),
            l(self.mapped),
            div(self.mapped, self.pf),
            l(self.bases),
            l(self.hq),
            l(self.hq_bases),
            l(self.q20),
            d(self.hq_mismatches.getMedian()?),
            ratio(self.mismatches.getSum()?, self.non_bisulfite as f64),
            ratio(self.hq_mismatches.getSum()?, self.hq_non_bisulfite as f64),
            div(self.indels, self.bases),
            stat(self.length.getMean())?,
            stat(self.length.getStandardDeviation())?,
            stat(self.length.getMedian())?,
            stat(self.length.getMedianAbsoluteDeviation())?,
            stat(self.length.getMin())?,
            stat(self.length.getMax())?,
            if align && has {
                d(self.aligned.getMean()?)
            } else {
                d(0.)
            },
            l(self.paired),
            div(self.paired, self.mapped),
            l(self.improper),
            div(self.improper, self.mapped),
            l(bad),
            div(self.positive, self.mapped),
            div(self.chimera, self.chimera_test),
            div(self.adapter, self.pf),
            ratio(self.soft as f64, total),
            ratio(self.hard as f64, total),
            if align {
                div(self.three, self.three_reads)
            } else {
                d(0.)
            },
        ];
        row.extend(
            names
                .iter()
                .map(|s| Value::str(s.as_deref().unwrap_or_default())),
        );
        Ok(row)
    }
}

#[derive(Default)]
pub(super) struct Group([Counts; 4]);
impl Group {
    pub fn add(&mut self, d: &Data) {
        self.0[d.category].add(d);
        if d.category != 0 {
            self.0[3].add(d);
        }
    }
    pub fn emit<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        report: &mut Report,
        names: &Labels,
        align: bool,
    ) -> Result<(), Fault> {
        if self.0.iter().any(|c| c.pf == 0 && c.total > 0) {
            return Err(picard_exception(
                ch,
                &JavaString::of("Input file contains no PF_READS."),
            ));
        }
        let [single, first, second, pair] = &self.0;
        let mut add = |c: &Counts, category: &str, bad| -> Result<(), Fault> {
            report.rows.push(
                c.row(category, bad, names, align)
                    .map_err(Fault::Internal)?,
            );
            Ok(())
        };
        if first.total > 0 {
            let a = first.bad_cycles();
            let b = second.bad_cycles();
            add(first, "FIRST_OF_PAIR", a)?;
            add(second, "SECOND_OF_PAIR", b)?;
            add(pair, "PAIR", a.wrapping_add(b))?;
        }
        if single.total > 0 || first.total == 0 {
            add(single, "UNPAIRED", single.bad_cycles())?;
        }
        Ok(())
    }

    pub fn histograms(&self, report: &mut Report) {
        let [single, _, _, pair] = &self.0;
        for (label, h) in [
            ("PAIRED_TOTAL_LENGTH_COUNT", &pair.length),
            ("PAIRED_ALIGNED_LENGTH_COUNT", &pair.aligned),
            ("UNPAIRED_TOTAL_LENGTH_COUNT", &single.length),
            ("UNPAIRED_ALIGNED_LENGTH_COUNT", &single.aligned),
        ] {
            report.histograms.push((label.into(), h.clone()));
        }
    }
}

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
use ruhtsjdk::htsjdk::samtools::{
    Cigar, SAMReadGroupRecord, SAMRecordError, metrics::MetricsFile, reference::ReferenceSequence,
};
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
}
impl PerUnitMetricCollector<SAMRecordAndReference>
    for GroupAlignmentSummaryMetricsPerUnitMetricCollector
{
    type File = MetricsFile<i32>;
    fn acceptRecord(&mut self, args: &SAMRecordAndReference) -> JResult<()> {
        let rec=args.getSamRecord().ok_or_else(||exception("java.lang.NullPointerException",r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadPairedFlag()" because the return value of "picard.metrics.SAMRecordAndReference.getSamRecord()" is null"#))?;
        if rec.borrow().getReadPairedFlag() {
            if rec.borrow().getFirstOfPairFlag().map_err(record_error)? {
                self.firstOfPairCollector.acceptRecord(args)?
            } else {
                self.secondOfPairCollector.acceptRecord(args)?
            }
            self.pairCollector.acceptRecord(args)
        } else {
            self.unpairedCollector.acceptRecord(args)
        }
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
    fn collectQualityData(
        &mut self,
        record: &SAMRecord,
        reference: Option<&ReferenceSequence>,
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
                    self.badCycleHistogram.increment(cycle(i as i32));
                }
            }
            return Ok(());
        }
        let hq = Self::isHighQualityMapping(record);
        let m = &mut self.metrics;
        if hq && !record.getSupplementaryAlignmentFlag() {
            m.PF_HQ_ALIGNED_READS += 1
        }
        let seq = reference.map(ReferenceSequence::getBases);
        let len = seq.map_or(i32::MAX, |s| s.len() as i32);
        let quals = record.getBaseQualities().unwrap_or_default();
        let mut mismatchCount = 0i64;
        let mut hqMismatchCount = 0i64;
        for block in record.getAlignmentBlocks().map_err(record_error)? {
            let start = block.getReadStart().wrapping_sub(1);
            let pos = block.getReferenceStart().wrapping_sub(1);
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
                m.PF_ALIGNED_BASES += 1;
                self.nonBisulfiteAlignedBases += i64::from(!conversion);
                if hq {
                    m.PF_HQ_ALIGNED_BASES += 1;
                    self.hqNonBisulfiteAlignedBases += i64::from(!conversion);
                    if element(quals, k)? as i8 >= BASE_QUALITY_THRESHOLD {
                        m.PF_HQ_ALIGNED_Q20_BASES += 1
                    }
                    hqMismatchCount += i64::from(mismatch);
                }
                // BAD_CYCLES restarts its offset in every alignment block.
                if mismatch || Seq::isNoCall(element(bases, k)?) {
                    self.badCycleHistogram.increment(cycle(i));
                }
            }
        }
        self.mismatchHistogram.increment(mismatchCount);
        self.hqMismatchHistogram.increment(hqMismatchCount);
        for el in record.getCigar().map_err(record_error)?.getCigarElements() {
            if matches!(el.getOperator(), Op::I | Op::D) {
                self.indels += 1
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
        if record.isSecondaryAlignment() {
            return Ok(());
        }
        self.collectReadData(&record)?;
        self.collectQualityData(&record, reference.as_deref())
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
