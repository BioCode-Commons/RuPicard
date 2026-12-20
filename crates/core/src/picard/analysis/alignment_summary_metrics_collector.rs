//! Port of `picard/analysis/AlignmentSummaryMetricsCollector.java` (owner: T11).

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
