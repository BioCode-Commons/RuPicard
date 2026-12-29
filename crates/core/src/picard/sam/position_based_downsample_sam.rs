//! Port of picard/sam/PositionBasedDownsampleSam.java (owner: T03).
#![allow(non_snake_case)]
use super::util::{physical_location_int::PhysicalLocationInt, read_name_parser::ReadNameParser};
use crate::{
    helpers::{
        exceptions,
        hts_records::AlignmentIo,
        lifecycle::log,
        progress::{RecordForms, progress_logger},
    },
    picard::cmdline::command_line_program::{NativeCommandLine, NativeResult, native_double_text},
};
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord, SamReader,
    util::{Histogram, IOUtil},
};
use rupicard_jdk::java::lang::math;
use rupicard_jdk::java::util::formatter::{fixed, general};
use std::collections::BTreeMap;

const PROGRAM: &str = "PositionBasedDownsampleSam";

pub struct PositionBasedDownsampleSam<'a> {
    pub FRACTION: f64,
    pub REMOVE_DUPLICATE_INFORMATION: bool,
    pub READ_NAME_REGEX: Option<&'a str>,
    pub STOP_AFTER: Option<i64>,
    pub ALLOW_MULTIPLE_DOWNSAMPLING_DESPITE_WARNINGS: bool,
    pub program: NativeCommandLine<'a>,
    readNameParser: ReadNameParser,
    total: i64,
    kept: i64,
    tileCoord: BTreeMap<i16, Coord>,
    xPositions: BTreeMap<i16, Histogram<i16>>,
    yPositions: BTreeMap<i16, Histogram<i16>>,
}
impl<'a> PositionBasedDownsampleSam<'a> {
    pub fn new(fraction: f64, program: NativeCommandLine<'a>) -> Self {
        Self {
            FRACTION: fraction,
            REMOVE_DUPLICATE_INFORMATION: true,
            READ_NAME_REGEX: Some(ReadNameParser::DEFAULT_READ_NAME_REGEX),
            STOP_AFTER: None,
            ALLOW_MULTIPLE_DOWNSAMPLING_DESPITE_WARNINGS: false,
            program,
            readNameParser: ReadNameParser::new(),
            total: 0,
            kept: 0,
            tileCoord: BTreeMap::new(),
            xPositions: BTreeMap::new(),
            yPositions: BTreeMap::new(),
        }
    }
    pub fn customCommandLineValidation(&self) -> Option<Vec<String>> {
        // Two comparisons intentionally allow NaN, as in Picard.
        if self.FRACTION < 0.0 || self.FRACTION > 1.0 {
            return Some(vec![format!(
                "FRACTION must be a value between 0 and 1, found: {}",
                native_double_text(self.FRACTION)
            )]);
        }
        None
    }
    pub fn doWork(&mut self, input: &str, output: &str, io: &AlignmentIo) -> NativeResult<i32> {
        IOUtil::assertFileIsReadable(input)?;
        IOUtil::assertFileIsWritable(output)?;
        io.refuse_input([input], output)?;
        let log = log(PROGRAM);
        log.info(["Checking to see if input file has been downsampled with this program before."]);
        self.checkProgramRecords(input, io)?;
        self.readNameParser = ReadNameParser::with_regex(self.READ_NAME_REGEX);
        log.info(["Starting first pass. Examining read distribution in tiles."]);
        self.fillTileMinMaxCoord(input, io)?;
        log.info(["First pass done."]);
        log.info(["Starting second pass. Outputting reads."]);
        self.outputSamRecords(input, output, io)?;
        log.info(["Second pass done."]);
        let finalP = self.kept as f64 / self.total as f64;
        if (finalP - self.FRACTION).abs() / (finalP.min(self.FRACTION) + 1e-10) > 0.2 {
            log.warnLazy(|| {
                format!(
                    "You've requested FRACTION={}, the resulting downsampling resulted in a rate of {}.",
                    general(self.FRACTION),
                    fixed(finalP)
                )
            });
        }
        log.infoLazy(|| {
            format!(
                "Finished! Kept {} out of {} reads (P={}).",
                self.kept,
                self.total,
                general(finalP)
            )
        });
        Ok(0)
    }
    fn outputSamRecords(
        &mut self,
        input: &str,
        output: &str,
        io: &AlignmentIo,
    ) -> NativeResult<()> {
        let mut reader = io.reader(input)?;
        let mut header = reader
            .getFileHeader()
            .ok_or("Missing SAM header")?
            .tryClone()?;
        let record = self.program.getPGRecord(&header);
        header.addProgramRecord(record)?;
        let mut writer = io.writer(header, true, output)?;
        let mut progress = progress_logger(PROGRAM, 10_000_000, "Processed", "records");
        let selector = CircleSelector::new(self.FRACTION)?;
        for result in reader.iterator()? {
            // The enhanced for-loop fetches a record even when the limit is zero.
            let mut rec = result?;
            if self.STOP_AFTER.is_some_and(|n| self.total >= n) {
                break;
            }
            self.total = self.total.wrapping_add(1);
            let pos = self.getSamRecordLocation(&rec)?;
            // The Java class allocates these histograms without incrementing them.
            let tile = pos.tile;
            self.xPositions
                .entry(tile)
                .or_insert_with(|| Histogram::withLabels(format!("{tile}-xpos"), "count"));
            self.yPositions
                .entry(tile)
                .or_insert_with(|| Histogram::withLabels(format!("{tile}-ypos"), "count"));
            if selector.select(&pos, self.tileCoord.entry(tile).or_insert_with(Coord::new)) {
                if self.REMOVE_DUPLICATE_INFORMATION {
                    rec.setDuplicateReadFlag(false);
                }
                progress.addAndRecord(rec, |rec| writer.addAlignment(rec))?;
                self.kept = self.kept.wrapping_add(1);
            } else {
                progress.record(&rec)?;
            }
        }
        writer.close()?;
        reader.close()?;
        Ok(())
    }
    fn checkProgramRecords(&self, input: &str, io: &AlignmentIo) -> NativeResult<()> {
        let mut reader = io.reader(input)?;
        for pg in reader
            .getFileHeader()
            .ok_or("Missing SAM header")?
            .getProgramRecords()
        {
            if pg.getProgramName() == Some(PROGRAM) {
                let text = || {
                    format!(
                        "Found previous Program Record that indicates that this file has been downsampled already with this program. Operation not supported! Previous PG: {}",
                        pg.toString()
                    )
                };
                if !self.ALLOW_MULTIPLE_DOWNSAMPLING_DESPITE_WARNINGS {
                    let text = text();
                    log(PROGRAM).error([&text]);
                    return Err(exceptions::error("picard.PicardException", text).into());
                }
                log(PROGRAM).warnLazy(text);
            }
        }
        reader.close()?;
        Ok(())
    }
    fn fillTileMinMaxCoord(&mut self, input: &str, io: &AlignmentIo) -> NativeResult<()> {
        let mut reader = io.reader(input)?;
        // Java uses a local int here, distinct from the long second-pass counter.
        let mut total = 0i32;
        let mut progress = progress_logger(PROGRAM, 10_000_000, "Read", "records");
        for result in reader.iterator()? {
            let rec = result?;
            if self.STOP_AFTER.is_some_and(|n| i64::from(total) >= n) {
                break;
            }
            total = total.wrapping_add(1);
            progress.record(&rec)?;
            let loc = self.getSamRecordLocation(&rec)?;
            let pos = self.tileCoord.entry(loc.tile).or_insert_with(Coord::new);
            pos.maxX = pos.maxX.max(loc.x);
            pos.minX = pos.minX.min(loc.x);
            pos.maxY = pos.maxY.max(loc.y);
            pos.minY = pos.minY.min(loc.y);
            pos.count = pos.count.wrapping_add(1);
        }
        for c in self.tileCoord.values_mut() {
            let diffX = c.maxX.wrapping_sub(c.minX);
            let diffY = c.maxY.wrapping_sub(c.minY);
            if c.count == 0 {
                return Err(exceptions::error("java.lang.ArithmeticException", "/ by zero").into());
            }
            let dx = diffX.wrapping_div(c.count);
            let dy = diffY.wrapping_div(c.count);
            c.maxX = c.maxX.wrapping_add(dx);
            c.minX = c.minX.wrapping_sub(dx);
            c.maxY = c.maxY.wrapping_add(dy);
            c.minY = c.minY.wrapping_sub(dy);
        }
        reader.close()?;
        Ok(())
    }
    fn getSamRecordLocation(&mut self, rec: &SAMRecord) -> NativeResult<PhysicalLocationInt> {
        let mut pos = PhysicalLocationInt::default();
        let name = rec.tryGetReadName()?.ok_or_else(|| {
            exceptions::error("java.lang.NullPointerException", "missing read name")
        })?;
        self.readNameParser.addLocationInformation(name, &mut pos)?;
        Ok(pos)
    }
}
struct CircleSelector {
    radiusSquared: f64,
    offset: f64,
    positiveSelection: bool,
}
impl CircleSelector {
    fn new(fraction: f64) -> NativeResult<Self> {
        let (p, positiveSelection) = if fraction > 0.5 {
            (1.0 - fraction, false)
        } else {
            (fraction, true)
        };
        let radiusSquared = p / std::f64::consts::PI;
        if p < 0.0 {
            return Err(
                exceptions::error("picard.PicardException", "This shouldn't happen...").into(),
            );
        }
        let offset = math::sqrt(radiusSquared - p * p / 4.0);
        Ok(Self {
            radiusSquared,
            offset,
            positiveSelection,
        })
    }
    fn roundedPart(&self, x: f64) -> f64 {
        x - math::round_f64(x) as f64
    }
    fn select(&self, coord: &PhysicalLocationInt, tileCoord: &Coord) -> bool {
        let x = self.roundedPart(
            f64::from(coord.x.wrapping_sub(tileCoord.minX))
                / f64::from(tileCoord.maxX.wrapping_sub(tileCoord.minX))
                - self.offset,
        );
        let y = self.roundedPart(
            f64::from(coord.y.wrapping_sub(tileCoord.minY))
                / f64::from(tileCoord.maxY.wrapping_sub(tileCoord.minY))
                - self.offset,
        );
        // Math.pow(value, 2) is a square. Keep the strict comparison and XOR:
        // zero extents propagate NaN, for which a <= comparison would differ.
        let distanceSquared = x * x + y * y;
        (distanceSquared > self.radiusSquared) ^ self.positiveSelection
    }
}
struct Coord {
    minX: i32,
    minY: i32,
    maxX: i32,
    maxY: i32,
    count: i32,
}
impl Coord {
    fn new() -> Self {
        Self {
            minX: 0,
            minY: 0,
            maxX: 0,
            maxY: 0,
            count: 0,
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn selector_keeps_java_nan_and_signed_half_boundaries() {
        let pos = PhysicalLocationInt {
            tile: 0,
            x: 0,
            y: 0,
        };
        let empty = Coord::new();
        let half = CircleSelector::new(0.5).unwrap();
        assert_eq!(half.roundedPart(0.5), -0.5);
        assert_eq!(half.roundedPart(-0.5), -0.5);
        assert!(half.select(&pos, &empty));
        assert!(!CircleSelector::new(1.0).unwrap().select(&pos, &empty));
        assert!(CircleSelector::new(f64::NAN).unwrap().select(&pos, &empty));
        assert!(CircleSelector::new(-0.1).is_err());
    }
    #[test]
    fn selector_wraps_coordinates_before_converting_to_double() {
        let extent = Coord {
            minX: i32::MIN,
            maxX: i32::MAX,
            minY: 0,
            maxY: 1,
            count: 3,
        };
        let pos = PhysicalLocationInt {
            tile: 1,
            x: i32::MAX,
            y: 0,
        };
        assert!(CircleSelector::new(0.0).unwrap().select(&pos, &extent));
    }
}
