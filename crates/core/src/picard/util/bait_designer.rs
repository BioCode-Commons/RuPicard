//! Port of `picard/util/BaitDesigner.java` (owner: T06).
use crate::helpers::{
    hts_intervals::{io_exception, log, unmapped, write_intervals},
    hts_records::{self as hts, field, file},
    hts_records2::{flag, sam_error},
};
use crate::picard::{
    cmdline::command_line_program::{Clp, Program},
    picard_exception::picard_exception_from,
};
use ruhtsjdk::htsjdk::samtools::{
    reference::ReferenceSequenceFileWalker,
    util::{Interval, IntervalList, OverlapDetector, SequenceUtil},
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    arguments::{self, Target},
    bytes,
    functions::integer_text,
    runtime::{self, Level},
};
use std::{
    fs::File,
    io::{BufWriter, Write},
};

const CLASS: &str = "picard.util.BaitDesigner";
#[derive(Default)]
pub struct BaitDesigner;
struct Design {
    size: i32,
    offset: i32,
    min: i32,
    repeat: i32,
    pool: i32,
    merge: bool,
    strand: bool,
    simple: bool,
    fill: bool,
    agilent: bool,
    name: String,
    base: String,
    left: String,
    right: String,
}
struct Bait {
    interval: Interval,
    sequence: String,
}
struct Position {
    start: i32,
    index: i32,
    count: i32,
}
fn masked(seq: &[u8]) -> i32 {
    seq.iter()
        .filter(|&&b| !matches!(b, b'A' | b'C' | b'G' | b'T'))
        .count() as i32
}
fn output<T: Transport>(ch: &mut Channel<T>, file: &str) -> Result<BufWriter<File>, Fault> {
    File::create(file)
        .map(BufWriter::new)
        .map_err(|_| bytes::failed_io_util_open(ch, &JavaString::of(file), true))
}
fn wrap<T: Transport>(ch: &mut Channel<T>, err: Fault, message: &str) -> Fault {
    match err {
        Fault::Thrown(t) => picard_exception_from(ch, &JavaString::of(message), &t),
        other => other,
    }
}
fn string<T: Transport>(clp: &mut Clp<'_, T>, key: &str) -> Result<String, Fault> {
    match field(clp, CLASS, key)? {
        Value::Str(s) => Ok(s.to_string_lossy()),
        _ => Err(Fault::Internal(format!("missing {key}"))),
    }
}
fn number<T: Transport>(clp: &mut Clp<'_, T>, key: &str) -> Result<i32, Fault> {
    match field(clp, CLASS, key)? {
        Value::Int(i) => Ok(i),
        _ => Err(Fault::Internal(format!("missing {key}"))),
    }
}

impl Design {
    fn targets(&self, padded: &IntervalList) -> Result<Vec<Interval>, Fault> {
        // Picard discards the return value of uniqued(). Keep input order here.
        let estimate = |start: i32, end: i32| {
            self.min
                .max((end - start + 1 - self.size) / self.offset + 1)
        };
        let mut targets: Vec<Interval> = Vec::new();
        for next in padded.iterator() {
            if self.merge
                && let Some(prev) = targets.last_mut()
                && prev.getContig() == next.getContig()
                && estimate(prev.getStart(), prev.getEnd())
                    + estimate(next.getStart(), next.getEnd())
                    >= estimate(prev.getStart(), next.getEnd())
            {
                *prev = Interval::withStrandAndName(
                    prev.getContig(),
                    prev.getStart(),
                    prev.getEnd().max(next.getEnd()),
                    prev.isNegativeStrand(),
                    prev.getName(),
                );
            } else {
                targets.push(next.clone());
            }
        }
        Ok(targets)
    }
    fn positions(&self, t: &Interval, seq: &[u8]) -> Vec<Position> {
        let length = seq.len() as i32;
        if self.simple {
            let last = t.getEnd().min(length - self.size);
            let count = 1 + (last - t.getStart()).div_euclid(self.offset);
            return (t.getStart()..last)
                .step_by(self.offset as usize)
                .enumerate()
                .map(|(i, start)| Position {
                    start,
                    index: i as i32 + 1,
                    count,
                })
                .collect();
        }
        let extra = (self.size + self.offset * (self.min - 1) - t.length()).max(0);
        let left = (t.getStart() - extra / 2).max(1);
        let right = (t.getEnd() + extra - extra / 2).min(length);
        let span = right - left + 1;
        let count = 1 + ((span - self.size) as f64 / self.offset as f64).ceil() as i32;
        let first = (left - (self.size + self.offset * (count - 1) - span) / 2).max(1);
        let mut result = Vec::new();
        let fits = |s: i32| {
            s >= 1
                && s <= length - self.size + 1
                && masked(&seq[(s - 1) as usize..(s - 1 + self.size) as usize]) <= self.repeat
        };
        for index in 1..=count {
            let mut start = first + (index - 1) * self.offset;
            if start > length - self.size + 1 {
                break;
            }
            if !fits(start) {
                for delta in 1..=self.offset * 3 / 4 {
                    if fits(start - delta) {
                        start -= delta;
                        break;
                    }
                    if fits(start + delta) {
                        start += delta;
                        break;
                    }
                }
            }
            result.push(Position {
                start,
                index,
                count,
            });
        }
        result
    }
    fn design<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        walker: &mut ReferenceSequenceFileWalker<'_>,
        targets: &IntervalList,
    ) -> Result<(Vec<Bait>, i32), Fault> {
        let mut baits = Vec::new();
        let mut discarded = 0;
        let caps = hts::order_caps(ch)?;
        // Indices restart at each target. Cache the formatted integer column.
        let mut labels = vec![String::new()];
        for t in targets.iterator() {
            let seq = walker
                .get(targets.getHeader().getSequenceIndex(t.getContig()))
                .map_err(|e| sam_error(ch, &e))?
                .getBases();
            let positions = self.positions(t, seq);
            if let Some(p) = positions.first()
                && p.count >= labels.len() as i32
            {
                let indices = (labels.len() as i32..=p.count).collect::<Vec<_>>();
                labels.extend(integer_text(ch, &caps, None, &indices)?);
            }
            for Position {
                start,
                index,
                count,
            } in positions
            {
                let end = start + self.size - 1;
                let mut bases = seq[(start - 1) as usize..end as usize].to_vec();
                if self.strand && t.isNegativeStrand() {
                    SequenceUtil::reverseComplementInPlace(&mut bases);
                }
                if masked(&bases) > self.repeat {
                    discarded += 1;
                    continue;
                }
                let id = &labels[index as usize];
                let zeros = "0".repeat(labels[count as usize].len().saturating_sub(id.len()));
                let name = format!("{}_bait#{zeros}{id}", t.getName().unwrap_or("null"));
                let interval = Interval::withStrandAndName(
                    t.getContig(),
                    start,
                    end,
                    t.isNegativeStrand(),
                    Some(&name),
                );
                let sequence = String::from_utf8(bases).map_err(unmapped)?;
                for _ in sequence
                    .bytes()
                    .filter(|b| !matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
                {
                    log(
                        ch,
                        CLASS,
                        Level::Warning,
                        &format!(
                            "Bait contains non-synthesizable bases: Bait{{name={name}, bases={sequence}}}"
                        ),
                    )?;
                }
                baits.push(Bait {
                    interval,
                    sequence: format!("{}{sequence}{}", self.left, self.right),
                });
            }
        }
        Ok((baits, discarded))
    }
    fn pools<T: Transport>(&self, ch: &mut Channel<T>, baits: &[Bait]) -> Result<(), Fault> {
        if self.pool == 0 || baits.is_empty() {
            return Ok(());
        }
        let copies = if self.fill {
            (self.pool as usize / baits.len()).max(1)
        } else {
            1
        };
        let prefix = self.name.chars().take(8).collect::<String>();
        let caps = hts::order_caps(ch)?;
        let ids = if self.agilent {
            integer_text(
                ch,
                &caps,
                Some("000000"),
                &(1..=baits.len() as i32).collect::<Vec<_>>(),
            )?
        } else {
            Vec::new()
        };
        let mut written = 0;
        let mut files: Option<(BufWriter<File>, Option<BufWriter<File>>)> = None;
        for copy in 0..copies {
            for (j, bait) in baits.iter().enumerate() {
                if written % self.pool == 0 {
                    if let Some((mut fa, txt)) = files.take() {
                        fa.flush().map_err(|e| io_exception(ch, e))?;
                        if let Some(mut txt) = txt {
                            txt.flush().map_err(|e| io_exception(ch, e))?;
                        }
                    }
                    let path = format!("{}.pool{}.design", self.base, written / self.pool);
                    let fa = output(ch, &format!("{path}.fasta"))?;
                    let txt = if self.agilent {
                        Some(output(ch, &format!("{path}.txt"))?)
                    } else {
                        None
                    };
                    files = Some((fa, txt));
                }
                written += 1;
                let (fa, txt) = files
                    .as_mut()
                    .ok_or_else(|| Fault::Internal("missing pool".into()))?;
                let rc;
                let seq = if copy % 2 == 1 {
                    rc = SequenceUtil::reverseComplement(&bait.sequence);
                    &rc
                } else {
                    &bait.sequence
                };
                write_bait(ch, fa, bait, seq)?;
                if let Some(txt) = txt {
                    writeln!(txt, "{prefix}_{}\t{}", ids[j], seq.to_ascii_uppercase())
                        .map_err(|e| io_exception(ch, e))?;
                }
            }
        }
        // The final CloserUtil.close ignores IOException.
        drop(files);
        Ok(())
    }
}

fn write_bait<T: Transport>(
    ch: &mut Channel<T>,
    out: &mut BufWriter<File>,
    bait: &Bait,
    seq: &str,
) -> Result<(), Fault> {
    writeln!(out, ">{}\n{seq}", bait.interval.getName().unwrap_or("null")).map_err(|e| {
        let cause = io_exception(ch, e);
        wrap(ch, cause, "Error writing out bait information.")
    })
}

struct Statistics {
    target: i32,
    territory: i32,
    intersection: i32,
    zero: i32,
}
fn statistics(targets: &IntervalList, baits: &IntervalList) -> Result<Statistics, Fault> {
    let target = targets.getUniqueBaseCount().map_err(unmapped)? as i32;
    let territory = baits.getUniqueBaseCount().map_err(unmapped)? as i32;
    let detector = OverlapDetector::create(baits.getIntervals()).map_err(unmapped)?;
    let mut intersection = 0i32;
    let mut zero = 0;
    for t in targets.iterator() {
        let hits = detector.getOverlaps(t);
        if hits.is_empty() {
            zero += 1;
        }
        // Only the sum is used, so the order of the overlaps is immaterial.
        for b in hits {
            intersection =
                intersection.wrapping_add(t.getIntersectionLength(&b).map_err(unmapped)?);
        }
    }
    Ok(Statistics {
        target,
        territory,
        intersection,
        zero,
    })
}

fn parameters<T: Transport>(
    clp: &mut Clp<'_, T>,
    path: &str,
    stats: Statistics,
    targets: &IntervalList,
    baits: &IntervalList,
) -> Result<(), Fault> {
    let Statistics {
        target,
        territory,
        intersection,
        zero,
    } = stats;
    let mut out = output(clp.ch, path)?;
    for key in [
        "USAGE_SUMMARY",
        "USAGE_DETAILS",
        "TARGETS",
        "DESIGN_NAME",
        "LEFT_PRIMER",
        "RIGHT_PRIMER",
        "DESIGN_STRATEGY",
        "BAIT_SIZE",
        "MINIMUM_BAITS_PER_TARGET",
        "BAIT_OFFSET",
        "PADDING",
        "REPEAT_TOLERANCE",
        "POOL_SIZE",
        "FILL_POOLS",
        "DESIGN_ON_TARGET_STRAND",
        "MERGE_NEARBY_TARGETS",
        "OUTPUT_AGILENT_FILES",
        "OUTPUT_DIRECTORY",
    ] {
        let target = if key.starts_with("USAGE_") {
            Target::Static
        } else {
            Target::Object(clp.carrier)
        };
        let v = arguments::field_get(clp.ch, target, CLASS, key)?;
        let s = match v {
            Value::File(s) | Value::Str(s) | Value::Enum { name: s, .. } => s,
            Value::Null => continue,
            _ => runtime::to_string(clp.ch, &v)?,
        };
        writeln!(out, "{key}={s}").map_err(|e| io_exception(clp.ch, e))?;
    }
    for (key, n) in [
        ("TARGET_TERRITORY", target),
        ("TARGET_COUNT", targets.size()),
        ("BAIT_TERRITORY", territory),
        ("BAIT_COUNT", baits.size()),
        ("BAIT_TARGET_TERRITORY_INTERSECTION", intersection),
        ("ZERO_BAIT_TARGETS", zero),
    ] {
        writeln!(out, "{key}={n}").map_err(|e| io_exception(clp.ch, e))?;
    }
    let efficiency = runtime::to_string(
        clp.ch,
        &Value::Double((target as f64 / territory as f64).to_bits()),
    )?;
    writeln!(out, "DESIGN_EFFICIENCY={efficiency}")
        .and_then(|_| out.flush())
        .map_err(|e| io_exception(clp.ch, e))
}

impl<T: Transport> Program<T> for BaitDesigner {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = file(clp, CLASS, "TARGETS")?;
        let dir = file(clp, CLASS, "OUTPUT_DIRECTORY")?;
        let reference = clp
            .reference_sequence
            .clone()
            .ok_or_else(|| Fault::Internal("missing reference".into()))?;
        let name = string(clp, "DESIGN_NAME")?;
        let padding = number(clp, "PADDING")?;
        let Value::Enum { name: strategy, .. } = field(clp, CLASS, "DESIGN_STRATEGY")? else {
            return Err(Fault::Internal("missing design strategy".into()));
        };
        let opts = Design {
            base: format!("{dir}/{name}"),
            name,
            left: string(clp, "LEFT_PRIMER")?,
            right: string(clp, "RIGHT_PRIMER")?,
            size: number(clp, "BAIT_SIZE")?,
            min: number(clp, "MINIMUM_BAITS_PER_TARGET")?,
            offset: number(clp, "BAIT_OFFSET")?,
            pool: number(clp, "POOL_SIZE")?,
            repeat: number(clp, "REPEAT_TOLERANCE")?,
            merge: flag(clp, CLASS, "MERGE_NEARBY_TARGETS")?,
            strand: flag(clp, CLASS, "DESIGN_ON_TARGET_STRAND")?,
            fill: flag(clp, CLASS, "FILL_POOLS")?,
            agilent: flag(clp, CLASS, "OUTPUT_AGILENT_FILES")?,
            simple: strategy.eq_str("Simple"),
        };
        let ch = &mut *clp.ch;
        bytes::assert_file_is_readable(ch, &JavaString::of(&input))?;
        bytes::assert_file_is_readable(ch, &reference)?;
        bytes::assert_directory_is_writable(ch, &JavaString::of(&dir))?;
        let original = IntervalList::fromFile(&input)
            .map_err(|e| crate::helpers::hts_intervals::input_error(ch, e))?;
        let padded = original.padded(padding).map_err(unmapped)?;
        log(
            ch,
            CLASS,
            Level::Info,
            &format!("Starting with {} targets.", padded.size()),
        )?;
        padded.uniqued().map_err(unmapped)?;
        log(
            ch,
            CLASS,
            Level::Info,
            &format!("After uniquing {} targets remain.", padded.size()),
        )?;
        let rows = opts.targets(&padded)?;
        if opts.merge {
            if rows.is_empty() {
                return Err(hts::exception(ch, "java.util.NoSuchElementException", None));
            }
            log(
                ch,
                CLASS,
                Level::Info,
                &format!(
                    "After collapsing nearby targets {} targets remain.",
                    rows.len()
                ),
            )?;
        }
        let mut targets = IntervalList::new(original.getHeader().tryClone().map_err(unmapped)?);
        for row in rows {
            targets.add(row).map_err(unmapped)?;
        }
        let mut walker = ReferenceSequenceFileWalker::fromFile(reference.to_string_lossy())
            .map_err(|e| sam_error(ch, &e))?;
        if let Err(e) = SequenceUtil::assertSequenceDictionariesEqual(
            walker.getSequenceDictionary(),
            targets.getHeader().getSequenceDictionary(),
        ) {
            let cause = hts::exception(ch, e.className(), Some(e.getMessage()));
            let a = runtime::file_absolute_path(ch, &reference)?;
            let b = runtime::file_absolute_path(ch, &JavaString::of(&input))?;
            return Err(wrap(
                ch,
                cause,
                &format!(
                    "Sequence dictionary for ({a}) does not match sequence dictionary for ({b})"
                ),
            ));
        }
        let (baits, discarded) = opts.design(ch, &mut walker, &targets)?;
        let mut list = IntervalList::new(targets.getHeader().tryClone().map_err(unmapped)?);
        for bait in &baits {
            list.add(bait.interval.clone()).map_err(unmapped)?;
        }
        let stats = statistics(&targets, &list)?;
        log(
            ch,
            CLASS,
            Level::Info,
            &format!(
                "Designed and kept {} baits, discarded {discarded}",
                baits.len()
            ),
        )?;
        let base = &opts.base;
        write_intervals(ch, &original, &format!("{base}.targets.interval_list"))?;
        write_intervals(ch, &list, &format!("{base}.baits.interval_list"))?;
        parameters(
            clp,
            &format!("{base}.design_parameters.txt"),
            stats,
            &targets,
            &list,
        )
        .map_err(|e| wrap(clp.ch, e, "Error writing out parameters file."))?;
        let mut fa = output(clp.ch, &format!("{base}.design.fasta"))?;
        for bait in &baits {
            write_bait(clp.ch, &mut fa, bait, &bait.sequence)?;
        }
        drop(fa);
        opts.pools(clp.ch, &baits)
            .map_err(|e| wrap(clp.ch, e, "Error while writing pool files."))?;
        Ok(0)
    }
}
