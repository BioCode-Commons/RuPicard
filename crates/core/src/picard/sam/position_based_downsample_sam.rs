//! Port of `picard/sam/PositionBasedDownsampleSam.java` (owner: T03).
use crate::helpers::{
    hts_records as hts, hts_records2 as bam, hts_records3 as records, hts_sort::info,
};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;
use crate::picard::sam::markduplicates::util::abstract_mark_duplicates_command_line_program::caps;
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SamReader};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_jdk::java::lang::math;
use rupicard_spi::{
    functions,
    runtime::{self, Level},
};
use std::collections::BTreeMap;

const CLASS: &str = "picard.sam.PositionBasedDownsampleSam";
const PROGRAM: &str = "PositionBasedDownsampleSam";

#[derive(Default)]
pub struct PositionBasedDownsampleSam;

// ReadNameParser's optimized path (as in OpticalDuplicateFinder). The
// no-logger constructor leaves failed locations at PhysicalLocationInt's
// defaults. Only the tile is narrowed to a short.
fn location(name: &str) -> Result<Option<[i32; 3]>, &str> {
    let mut coords = [-1; 3];
    for (coord, field) in coords.iter_mut().rev().zip(name.rsplit(':')) {
        let number = field.strip_prefix('-').unwrap_or(field);
        if !number.as_bytes().first().is_some_and(u8::is_ascii_digit) {
            return Err(field);
        }
        let value = number
            .bytes()
            .take_while(u8::is_ascii_digit)
            .fold(0i32, |v, b| {
                v.wrapping_mul(10).wrapping_add(i32::from(b - b'0'))
            });
        *coord = if number == field {
            value
        } else {
            value.wrapping_neg()
        };
    }
    Ok(matches!(
        name.split(':').count() - usize::from(name.starts_with(':')),
        5 | 7
    )
    .then_some(coords))
}
fn position(r: &SAMRecord) -> (i16, [i32; 2]) {
    let [tile, x, y] = r
        .getReadName()
        .and_then(|n| location(n).ok().flatten())
        .unwrap_or([-1; 3]);
    (tile as i16, [x, y])
}

#[derive(Default)]
struct Tile {
    min: [i32; 2],
    max: [i32; 2],
    count: i32,
}

impl Tile {
    fn include(&mut self, coords: [i32; 2]) {
        for (i, value) in coords.into_iter().enumerate() {
            self.min[i] = self.min[i].min(value);
            self.max[i] = self.max[i].max(value);
        }
        self.count = self.count.wrapping_add(1);
    }
    fn expand(&mut self) {
        for i in 0..2 {
            let delta = self.max[i]
                .wrapping_sub(self.min[i])
                .wrapping_div(self.count);
            self.max[i] = self.max[i].wrapping_add(delta);
            self.min[i] = self.min[i].wrapping_sub(delta);
        }
    }
    fn distances(&self, xy: [i32; 2], offset: f64) -> [f64; 2] {
        std::array::from_fn(|i| {
            let x = f64::from(xy[i].wrapping_sub(self.min[i]))
                / f64::from(self.max[i].wrapping_sub(self.min[i]))
                - offset;
            x - math::round_f64(x) as f64
        })
    }
}

fn log<T: Transport>(ch: &mut Channel<T>, level: Level, msg: JavaString) -> Result<(), Fault> {
    runtime::log(ch, CLASS, level, None, &[Value::Str(msg)])?;
    ch.flush()
}

impl<T: Transport> Program<T> for PositionBasedDownsampleSam {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        let (input, output) = hts::paths(clp, CLASS)?;
        let Value::Double(f) = hts::field(clp, CLASS, "FRACTION")? else {
            return Err(Fault::Internal("missing FRACTION".into()));
        };
        let fraction = f64::from_bits(f);
        let clear = bam::flag(clp, CLASS, "REMOVE_DUPLICATE_INFORMATION")?;
        let allow = bam::flag(clp, CLASS, "ALLOW_MULTIPLE_DOWNSAMPLING_DESPITE_WARNINGS")?;
        let limit = match hts::field(clp, CLASS, "STOP_AFTER")? {
            Value::Long(n) => n,
            _ => i64::MAX,
        };
        let ch = &mut *clp.ch;
        info(
            ch,
            CLASS,
            "Checking to see if input file has been downsampled with this program before.",
        )?;
        let mut previous = hts::open(ch, &input, &opts.validation_stringency)?;
        for pg in previous
            .getFileHeader()
            .ok_or_else(|| Fault::Internal("missing SAM header".into()))?
            .getProgramRecords()
        {
            if pg.getProgramName() == Some(PROGRAM) {
                let msg = JavaString::of(&format!(
                    "Found previous Program Record that indicates that this file has been downsampled already with this program. Operation not supported! Previous PG: {}",
                    pg.toString()
                ));
                log(
                    ch,
                    if allow { Level::Warning } else { Level::Error },
                    msg.clone(),
                )?;
                if !allow {
                    return Err(picard_exception(ch, &msg));
                }
            }
        }
        let _ = previous.close();
        info(
            ch,
            CLASS,
            "Starting first pass. Examining read distribution in tiles.",
        )?;
        let mut reader = hts::pipeline_reader(ch, &input, &opts.validation_stringency)?;
        let mut progress = records::Progress::new(ch, CLASS, "Read")?;
        let mut tiles = BTreeMap::<i16, Tile>::new();
        let mut count = 0i32;
        for item in reader.iterator().map_err(|e| hts::read_error(ch, e))? {
            let rec = item.map_err(|e| hts::read_error(ch, e))?;
            if i64::from(count) >= limit {
                break;
            }
            count = count.wrapping_add(1);
            progress.record(ch, &rec)?;
            let (tile, coords) = position(&rec);
            tiles.entry(tile).or_default().include(coords);
        }
        // Each expansion is independent and has no observable iteration order.
        for bounds in tiles.values_mut() {
            bounds.expand();
        }
        let _ = reader.close();
        info(ch, CLASS, "First pass done.")?;
        info(ch, CLASS, "Starting second pass. Outputting reads.")?;
        let mut progress = records::Progress::new(ch, CLASS, "Processed")?;
        let mut reader = hts::pipeline_reader(ch, &input, &opts.validation_stringency)?;
        let mut header = reader
            .getFileHeader()
            .ok_or_else(|| Fault::Internal("missing SAM header".into()))?
            .tryClone()
            .map_err(|e| hts::write_error(ch, e.into(), &output))?;
        let pg = records::program(clp, &header, PROGRAM)?;
        let ch = &mut *clp.ch;
        header
            .addProgramRecord(pg)
            .map_err(|e| hts::exception(ch, "java.lang.IllegalArgumentException", Some(e)))?;
        let mut writer = hts::writer_with_header(ch, header.into(), &output, &opts)?;
        let mut total = 0i64;
        let mut kept = 0i64;
        let result = (|| {
            writer.pipeline(ch, &output, &opts, |ch, writer| {
                let positive = fraction <= 0.5;
                let p = if positive { fraction } else { 1.0 - fraction };
                let radius_squared = p / std::f64::consts::PI;
                let offset = math::sqrt(radius_squared - p * p / 4.0);
                let caps = caps(runtime::memory(ch)?.max)?;
                let size = (caps.records as usize).min(4096);
                let mut iter = reader.iterator().map_err(|e| hts::read_error(ch, e))?;
                let mut pending = Vec::with_capacity(size);
                let mut distances = Vec::with_capacity(2 * size);
                loop {
                    let mut error = None;
                    while pending.len() < size {
                        let Some(item) = iter.next() else { break };
                        let rec = match item {
                            Ok(rec) => rec,
                            Err(e) => {
                                error = Some(e);
                                break;
                            }
                        };
                        if total >= limit {
                            break;
                        }
                        total = total.wrapping_add(1);
                        let (tile, xy) = position(&rec);
                        distances.extend(tiles.entry(tile).or_default().distances(xy, offset));
                        pending.push(rec);
                    }
                    // Math.pow for both axes of every record in one batch. Drain
                    // prior records before surfacing a deferred reader exception.
                    let end = pending.len() < size;
                    if !pending.is_empty() {
                        let squares = functions::pow_to(ch, &caps, &distances, 2.0)?;
                        distances.clear();
                        let (pairs, tail) = squares.as_chunks::<2>();
                        if !tail.is_empty() || pairs.len() != pending.len() {
                            return Err(Fault::Internal(
                                "unexpected Math.pow result length".into(),
                            ));
                        }
                        for (mut rec, pair) in pending.drain(..).zip(pairs) {
                            if (pair[0] + pair[1] > radius_squared) ^ positive {
                                if clear {
                                    rec.setDuplicateReadFlag(false);
                                }
                                writer.add(ch, &mut rec, &output)?;
                                kept = kept.wrapping_add(1);
                            }
                            progress.sync_before_record(ch, writer, &output)?;
                            progress.record(ch, &rec)?;
                        }
                    }
                    if let Some(e) = error {
                        return Err(hts::read_error(ch, e));
                    }
                    if end {
                        break;
                    }
                }
                Ok(())
            })?;
            writer.close(ch, &output)
        })();
        if let Err(e) = result {
            writer.abandon(ch)?;
            return Err(e);
        }
        let _ = reader.close();
        info(ch, CLASS, "Second pass done.")?;
        let actual = kept as f64 / total as f64;
        let rate = Value::Double(actual.to_bits());
        if (actual - fraction).abs() / (math::min_f64(actual, fraction) + 1e-10) > 0.2 {
            let warning = runtime::format(
                ch,
                "You've requested FRACTION=%g, the resulting downsampling resulted in a rate of %f.",
                &[Value::Double(f), rate.clone()],
            )?;
            log(ch, Level::Warning, warning)?;
        }
        let msg = runtime::format(
            ch,
            "Finished! Kept %d out of %d reads (P=%g).",
            &[Value::Long(kept), Value::Long(total), rate],
        )?;
        log(ch, Level::Info, msg)?;
        Ok(0)
    }
}
