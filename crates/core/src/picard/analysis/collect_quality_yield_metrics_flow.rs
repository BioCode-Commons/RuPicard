//! Port of `picard/analysis/CollectQualityYieldMetricsFlow.java` (owner: T30).

use super::single_pass_sam_program::boolean;
use crate::helpers::hts_metrics2::{Pass, Report, pair_error, run};
use crate::helpers::hts_metrics3::{bounds, null};
use crate::helpers::hts_records::exception;
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;
use crate::picard::sam::markduplicates::util::abstract_mark_duplicates_command_line_program::caps;
use ruhtsjdk::htsjdk::samtools::util::Histogram;
use ruhtsjdk::htsjdk::samtools::{CigarElement, CigarOperator, SAMFileHeader, SAMRecord, SAMUtils};
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, functions, runtime};
use std::collections::BTreeMap;

const CLASS: &str = "picard.analysis.CollectQualityYieldMetricsFlow";
const COLUMNS: &str = concat!(
    "TOTAL_READS\tPF_READS\tMEAN_PF_READ_NUMBER_OF_FLOWS\tPF_FLOWS\t",
    "PF_Q20_FLOWS\tPCT_PF_Q20_FLOWS\tPF_Q30_FLOWS\tPCT_PF_Q30_FLOWS\tPF_Q20_EQUIVALENT_YIELD"
);

#[derive(Default)]
pub struct CollectQualityYieldMetricsFlow;

impl<T: Transport> Program<T> for CollectQualityYieldMetricsFlow {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        run::<Collector, _>(clp)
    }
}

struct Collector {
    secondary: bool,
    supplemental: bool,
    histogram: bool,
    caps: Caps,
    heap: u64,
    probability: Vec<f64>,
    work: FlowBuffers,
    log10: BTreeMap<u64, f64>,
    max_classes: BTreeMap<String, i32>,
    reads: i64,
    pf: i64,
    flows: i64,
    q20: i64,
    q30: i64,
    sum: i64,
    counts: Histogram<i32>,
    cycles: Vec<Cycle>,
}

#[derive(Default)]
struct FlowBuffers {
    key: Vec<usize>,
    column: Vec<f64>,
    errors: Vec<f64>,
    logs: Vec<f64>,
    missing: Vec<f64>,
    indices: Vec<usize>,
    scores: Vec<i32>,
}

// SeriesStats receives averages of one to four integral scores. Twelfths
// give exact ordered bin keys. Sum the actual doubles in encounter order.
#[derive(Default)]
struct Cycle {
    count: i32,
    sum: f64,
    bins: BTreeMap<i32, i64>,
}

impl Cycle {
    fn add(&mut self, scores: &[i32]) {
        let sum = scores.iter().sum::<i32>();
        self.sum += f64::from(sum) / scores.len() as f64;
        self.count = self.count.wrapping_add(1);
        let bin = self.bins.entry(sum * 12 / scores.len() as i32).or_default();
        *bin = bin.wrapping_add(1);
    }

    fn percentile(&self, percent: f64) -> f64 {
        let mut index = (f64::from(self.count) * percent / 100.) as i32;
        for (&value, &size) in &self.bins {
            if i64::from(index) < size {
                return f64::from(value) / 12.;
            }
            index = index.wrapping_sub(size as i32);
        }
        f64::NAN
    }
}

impl Pass for Collector {
    fn setup<T: Transport>(
        clp: &mut Clp<'_, T>,
        _: &SAMFileHeader,
        _: &JavaString,
        output: &JavaString,
    ) -> Result<Self, Fault> {
        bytes::assert_file_is_writable(clp.ch, output)?;
        let heap = runtime::memory(clp.ch)?.max;
        let caps = caps(heap)?;
        let exponents: Vec<_> = (0..=255u8).map(|q| -f64::from(q as i8) / 10.).collect();
        Ok(Self {
            secondary: boolean(clp, CLASS, "INCLUDE_SECONDARY_ALIGNMENTS")?,
            supplemental: boolean(clp, CLASS, "INCLUDE_SUPPLEMENTAL_ALIGNMENTS")?,
            histogram: boolean(clp, CLASS, "INCLUDE_BQ_HISTOGRAM")?,
            heap: heap as u64,
            caps,
            probability: functions::pow_of(clp.ch, &caps, 10., &exponents)?,
            work: FlowBuffers::default(),
            log10: BTreeMap::new(),
            max_classes: BTreeMap::new(),
            reads: 0,
            pf: 0,
            flows: 0,
            q20: 0,
            q30: 0,
            sum: 0,
            counts: Histogram::new(),
            cycles: vec![],
        })
    }

    fn accept<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        rec: &SAMRecord,
        _: Option<&[u8]>,
    ) -> Result<(), Fault> {
        if rec.getReadLength() == 0
            || (!self.secondary && rec.isSecondaryAlignment())
            || (!self.supplemental && rec.getSupplementaryAlignmentFlag())
        {
            return Ok(());
        }
        self.reads = self.reads.wrapping_add(1);
        if rec.getReadFailsVendorQualityCheckFlag() {
            return Ok(());
        }
        self.errors(ch, rec)?;
        self.log_errors(ch)?;
        let errors = &self.work.errors;
        self.pf = self.pf.wrapping_add(1);
        self.flows = self.flows.wrapping_add(errors.len() as i64);
        let scores = &mut self.work.scores;
        scores.clear();
        for (i, &log) in self.work.logs.iter().enumerate() {
            // The argument of Math.round is nonnegative (normalized
            // probability <= 1). Nearest integer, ties toward positive.
            let mut q = (-10. * log).round() as i64;
            if errors[i] == 0. || !(0..=100).contains(&q) {
                let mut args = vec![Value::str(rec.getReadName().unwrap_or("null"))];
                if errors[i] == 0. {
                    args.push(Value::str(": zero errorProb on flow: "));
                    q = 100;
                } else {
                    args.extend([
                        Value::str(": qual "),
                        Value::Long(q),
                        Value::str(" is out of range on flow: "),
                    ]);
                    q = q.clamp(0, 100);
                }
                args.push(Value::Int(i as i32));
                runtime::log(ch, CLASS, runtime::Level::Warning, None, &args)?;
            }
            self.sum = self.sum.wrapping_add(q);
            self.q20 = self.q20.wrapping_add(i64::from(q >= 20));
            self.q30 = self.q30.wrapping_add(i64::from(q >= 30));
            if self.histogram {
                self.counts.increment(q as i32);
                scores.push(q as i32);
            }
        }
        let n = scores.len().div_ceil(4);
        if n > self.cycles.len() {
            self.cycles.resize_with(n, Cycle::default);
        }
        for (i, cycle) in scores.chunks(4).enumerate() {
            let index = if rec.getReadNegativeStrandFlag() {
                n - 1 - i
            } else {
                i
            };
            self.cycles[index].add(cycle);
        }
        Ok(())
    }

    fn finish<T: Transport>(self, clp: &mut Clp<'_, T>, output: &JavaString) -> Result<(), Fault> {
        let mut report = Report::default();
        let mean = if self.pf == 0 {
            0
        } else {
            self.flows.wrapping_div(self.pf) as i32
        };
        let fraction = |n| {
            Value::double(if self.flows == 0 {
                0.
            } else {
                n as f64 / self.flows as f64
            })
        };
        report.rows.push(vec![
            Value::Long(self.reads),
            Value::Long(self.pf),
            Value::Int(mean),
            Value::Long(self.flows),
            Value::Long(self.q20),
            fraction(self.q20),
            Value::Long(self.q30),
            fraction(self.q30),
            Value::Long(self.sum / 20),
        ]);
        if self.histogram {
            report.histograms.push(("QUAL_COUNT".into(), self.counts));
            for (name, p) in [("MEAN", 0.), ("MEDIAN", 50.), ("Q25", 25.), ("Q75", 75.)] {
                let mut hist = Histogram::new();
                for (i, cycle) in self.cycles.iter().enumerate() {
                    hist.incrementBy(
                        i as i32,
                        if p == 0. {
                            cycle.sum / f64::from(cycle.count)
                        } else {
                            cycle.percentile(p)
                        },
                    );
                }
                report.histograms.push((format!("{name}_CYCLE_QUAL"), hist));
            }
        }
        report.write(
            clp,
            output,
            "picard.analysis.CollectQualityYieldMetricsFlow$QualityYieldMetricsFlow",
            COLUMNS,
            "KEY",
        )
    }
}

// FlowBasedKeyCodec.baseArrayToKey. A no-call consumes the current flow.
fn key<T: Transport>(
    ch: &mut Channel<T>,
    bases: &[u8],
    order: &str,
    key: &mut Vec<usize>,
) -> Result<(), Fault> {
    if order.is_empty() {
        return Err(exception(
            ch,
            "java.lang.ArithmeticException",
            Some("/ by zero".into()),
        ));
    }
    let mut pos = 0;
    let mut skip = 0;
    key.clear();
    for &base in order.as_bytes().iter().cycle() {
        if pos == bases.len() {
            break;
        }
        let start = pos;
        while pos < bases.len() && (bases[pos] == base || bases[pos] == b'N') {
            pos += 1;
        }
        key.push(pos - start);
        skip = if pos == start { skip + 1 } else { 0 };
        if skip > order.len() {
            return Err(picard_exception(
                ch,
                &JavaString::of(&format!(
                    "baseArrayToKey periodGuard tripped, on {}, flowOrder: {order} This probably indicates the presence of a base (value) in the sequence that is not included in the provided flow order",
                    String::from_utf8_lossy(bases)
                )),
            ));
        }
    }
    Ok(())
}

fn clipped(element: Option<&CigarElement>) -> bool {
    element.is_some_and(|e| e.getOperator() == CigarOperator::HARD_CLIP && e.getLength() > 0)
}

fn spread(column: &mut [f64], run: usize, floor: f64) {
    if let Some(tail) = column.get_mut(run..)
        && !tail.is_empty()
    {
        let total = tail.iter().fold(0., |sum, &p| sum + p);
        tail.fill((total / tail.len() as f64).max(floor));
    }
}

impl Collector {
    // A flow's normalized probability depends on a small set of quality
    // scores and run lengths. Cache exact JVM results by input bits. Send
    // misses together, without reading ahead across a record or warning.
    fn log_errors<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<(), Fault> {
        let work = &mut self.work;
        work.logs.clear();
        work.indices.clear();
        work.missing.clear();
        for (i, &error) in work.errors.iter().enumerate() {
            if let Some(&log) = self.log10.get(&error.to_bits()) {
                work.logs.push(log);
            } else {
                work.logs.push(0.);
                work.missing.push(error);
                work.indices.push(i);
            }
        }
        if !work.missing.is_empty() {
            let logs = functions::math(ch, &self.caps, functions::Function::Log10, &work.missing)?;
            for (&i, log) in work.indices.iter().zip(logs) {
                work.logs[i] = log;
                if self.log10.len() == 4096 {
                    self.log10.clear();
                }
                self.log10.insert(work.errors[i].to_bits(), log);
            }
        }
        Ok(())
    }

    fn errors<T: Transport>(&mut self, ch: &mut Channel<T>, rec: &SAMRecord) -> Result<(), Fault> {
        let group = rec.getReadGroup().map_err(|e| pair_error(ch,e.into()))?
            .ok_or_else(|| null(ch, r#"Cannot invoke "htsjdk.samtools.SAMReadGroupRecord.getReadGroupId()" because the return value of "htsjdk.samtools.SAMRecord.getReadGroup()" is null"#))?;
        if !matches!(group.getPlatform(), Some("LS454" | "ULTIMA")) {
            return Err(picard_exception(
                ch,
                &JavaString::of("Reads should originate from a flow based platform"),
            ));
        }
        let max = if let Some(mc) = group.getAttribute("mc") {
            if let Some(&n) = self.max_classes.get(mc) {
                n
            } else {
                let Value::Int(n) =
                    runtime::parse_number(ch, runtime::Number::Integer, &JavaString::of(mc))?
                else {
                    return Err(Fault::Internal("mc is not an integer".into()));
                };
                self.max_classes.insert(mc.into(), n);
                n
            }
        } else {
            12
        };
        let order = group.getFlowOrder();
        if order.is_none() && group.getPlatform() == Some("ULTIMA") {
            return Err(exception(
                ch,
                "java.lang.RuntimeException",
                Some(format!(
                    "Malformed Ultima read group identified, aborting: {group}"
                )),
            ));
        }
        if !rec
            .hasAttribute("tp")
            .map_err(|e| exception(ch, e.className(), e.getMessageOrNull().map(str::to_owned)))?
        {
            return Err(picard_exception(
                ch,
                &JavaString::of("read missing flow matrix attribute: tp"),
            ));
        }
        let order = order.ok_or_else(|| {
            null(
                ch,
                r#"Cannot invoke "String.getBytes()" because "flowOrder" is null"#,
            )
        })?;
        key(
            ch,
            rec.getReadBases().unwrap_or_default(),
            order,
            &mut self.work.key,
        )?;
        if max.wrapping_add(1) < 0 {
            let size = runtime::to_string(ch, &Value::Int(max.wrapping_add(1)))?;
            return Err(exception(
                ch,
                "java.lang.NegativeArraySizeException",
                Some(size.to_string_lossy()),
            ));
        }
        if max < 0 {
            return Err(bounds(ch, 0, 0));
        }
        let max = max as usize;
        let quals = rec.getBaseQualities().unwrap_or_default();
        let tp = rec
            .getSignedByteArrayAttribute("tp")
            .map_err(|e| exception(ch, e.className(), e.getMessageOrNull().map(str::to_owned)))?
            .ok_or_else(|| Fault::Internal("missing tp after hasAttribute".into()))?
            .toVec();
        let t0 =
            SAMUtils::fastqToPhred(rec.getStringAttribute("t0").map_err(|e| {
                exception(ch, e.className(), e.getMessageOrNull().map(str::to_owned))
            })?)
            .map_err(|e| exception(ch, e.className(), Some(e.getMessage())))?;
        if let Some(t) = &t0 {
            if t.len() != tp.len() {
                return Err(picard_exception(
                    ch,
                    &JavaString::of(&format!(
                        "Illegal read len(t0)!=len(qual): {}",
                        rec.getReadName().unwrap_or("null")
                    )),
                ));
            }
            if t.len() < quals.len() {
                return Err(bounds(ch, t.len(), t.len()));
            }
        }
        let highest = quals.iter().map(|&q| q as i8).max().unwrap_or(0);
        let min = self.probability[if highest > 0 { highest as usize } else { 40 }];
        let floor = min / max as f64;
        let (left, right) = if rec.getReadUnmappedFlag() {
            (true, true)
        } else {
            let cigar = rec.getCigar().map_err(|e| pair_error(ch, e.into()))?;
            (
                clipped(cigar.getFirstCigarElement()),
                clipped(cigar.getLastCigarElement()),
            )
        };
        // Each flow is independent. Reuse one column, preserving summation
        // order and the distinct bounds of the call sum and normalization.
        let col = &mut self.work.column;
        if (max + 1) as u64 * 8 > self.heap {
            return Err(Fault::Internal(
                "flow column exceeds the JVM heap budget".into(),
            ));
        }
        col.resize(max + 1, floor);
        self.work.errors.clear();
        let mut offset = 0;
        let len = rec.getReadLength() as usize;
        for &run in &self.work.key {
            col.fill(floor);
            for i in offset..offset + run {
                let shift = *tp.get(i).ok_or_else(|| bounds(ch, i, tp.len()))? as i8;
                if shift != 0 {
                    let loc = (run as i32)
                        .wrapping_add(i32::from(shift))
                        .clamp(0, max as i32) as usize;
                    let q = *quals.get(i).ok_or_else(|| bounds(ch, i, quals.len()))?;
                    if col[loc] == floor {
                        col[loc] = 0.;
                    }
                    col[loc] += self.probability[q as usize];
                }
            }
            if run == 0
                && let Some(t) = &t0
                && offset != 0
                && offset != quals.len()
            {
                if offset > quals.len() {
                    return Err(bounds(ch, offset - 1, quals.len()));
                }
                let p = self.probability[t[offset - 1] as usize]
                    .min(self.probability[t[offset] as usize]);
                if max == 0 {
                    return Err(bounds(ch, 1, 1));
                }
                if p > min {
                    col[1] = floor.max(p);
                }
            }
            let sum = col[..max].iter().fold(0., |s, &p| s + p);
            let call = run.min(max);
            col[call] = (1. - sum).max(0.1);
            for (j, p) in col[..max].iter_mut().enumerate() {
                if j != run && *p <= floor {
                    *p = floor;
                }
            }
            if left && run > 0 && offset == 0 {
                spread(col, run, floor);
            }
            offset += run;
            if right && offset == len {
                spread(col, run, floor);
            }
            let sum = col.iter().fold(0., |s, &p| s + p.min(1.));
            self.work.errors.push(1. - col[call].min(1.) / sum);
        }
        Ok(())
    }
}
