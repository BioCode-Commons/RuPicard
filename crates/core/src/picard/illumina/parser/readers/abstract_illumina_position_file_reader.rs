//! Port of `picard/illumina/parser/readers/AbstractIlluminaPositionFileReader.java` (owner: T33A).
// Copyright (c) 2012 The Broad Institute. See licenses/picard-LICENSE.txt.

use crate::helpers::exceptions::{self, Outcome};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
pub use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use rupicard_jdk::java::util::formatter::fixed_float;
use std::any::Any;
use std::path::{Path, PathBuf};

// The original 9999999.99f literal rounds to ten million in binary32.
pub const MAX_POS: f32 = 10_000_000.0;
pub const MIN_POS: f32 = -10.0;
pub const S_LOCS_FILE: &str = "s.locs";

#[derive(Clone, Debug)]
pub struct PositionInfo {
    pub x_pos: f32,
    pub y_pos: f32,
    pub lane: i32,
    pub tile: i32,
    pub x_qseq_coord: i32,
    pub y_qseq_coord: i32,
}

impl PositionInfo {
    pub fn new(x: f32, y: f32, lane: i32, tile: i32) -> JResult<Self> {
        // Ordered comparisons admit NaN in either coordinate.
        if x < MIN_POS || y < MIN_POS || x > MAX_POS || y > MAX_POS {
            return Err(exceptions::error(
                "java.lang.IllegalArgumentException",
                format!(
                    "Cluster location not in the range {}..{}. x: {}; y: {}; lane: {lane}; tile: {tile}",
                    fixed_float(MIN_POS),
                    fixed_float(MAX_POS),
                    fixed_float(x),
                    fixed_float(y)
                ),
            ));
        }
        Ok(Self {
            x_pos: x,
            y_pos: y,
            x_qseq_coord: Self::pos_to_qseq_coord(x),
            y_qseq_coord: Self::pos_to_qseq_coord(y),
            lane,
            tile,
        })
    }

    fn pos_to_qseq_coord(pos: f32) -> i32 {
        // Preserve the two separate float roundings. Widen only for the
        // final half-unit addition so ties go towards positive infinity.
        let shifted = pos * 10.0_f32 + 1000.0_f32;
        (f64::from(shifted) + 0.5).floor() as i32
    }

    pub fn equals(&self, other: Option<&dyn Any>) -> bool {
        let Some(that) = other.and_then(|v| v.downcast_ref::<Self>()) else {
            return false;
        };
        std::ptr::eq(self, that)
            || (self.x_pos == that.x_pos
                && self.y_pos == that.y_pos
                && self.lane == that.lane
                && self.tile == that.tile
                && self.x_qseq_coord == that.x_qseq_coord
                && self.y_qseq_coord == that.y_qseq_coord)
    }
}

/// Explicit lane and tile values also permit a null file. Readers that
/// require an actual filename use the default PathBuf representation.
#[derive(Clone, Debug)]
pub struct AbstractIlluminaPositionFileReader<F = PathBuf> {
    file: F,
    lane: i32,
    tile: i32,
}

fn valid_extension(extension: &str) -> bool {
    if matches!(extension, "_pos.txt" | ".locs" | ".clocs") {
        return true;
    }
    let Some(suffix) = extension.strip_prefix("_pos.txt") else {
        return false;
    };
    // Picard's regex has an unescaped dot before gz and bz2.
    let mut chars = suffix.chars();
    !matches!(
        chars.next(),
        None | Some('\n' | '\r' | '\u{85}' | '\u{2028}' | '\u{2029}')
    ) && matches!(chars.as_str(), "gz" | "bz2")
}

impl AbstractIlluminaPositionFileReader {
    pub const MAX_POS: f32 = MAX_POS;
    pub const MIN_POS: f32 = MIN_POS;
    pub const S_LOCS_FILE: &'static str = S_LOCS_FILE;

    pub fn new(file: impl AsRef<Path>) -> JResult<Self> {
        let file = IOUtil::filePath(file.as_ref());
        let path = file.to_string_lossy();
        let name = path.rsplit('/').next().unwrap_or_default();
        let (lane, tile) = if name == S_LOCS_FILE {
            (0, 0)
        } else {
            Self::file_name_to_lane_and_tile(name)?
        };
        Ok(Self { file, lane, tile })
    }

    pub fn try_new(file: Option<&Path>) -> JResult<Self> {
        Self::new(file.ok_or_else(|| {
            exceptions::error(
                "java.lang.NullPointerException",
                r#"Cannot invoke "java.io.File.getName()" because "file" is null"#,
            )
        })?)
    }

    pub fn with_lane_and_tile(file: impl AsRef<Path>, lane: i32, tile: i32) -> Self {
        Self {
            file: IOUtil::filePath(file.as_ref()),
            lane,
            tile,
        }
    }

    pub fn with_nullable_lane_and_tile(
        file: Option<&Path>,
        lane: i32,
        tile: i32,
    ) -> AbstractIlluminaPositionFileReader<Option<PathBuf>> {
        AbstractIlluminaPositionFileReader {
            file: file.map(IOUtil::filePath),
            lane,
            tile,
        }
    }

    fn file_name_to_lane_and_tile(file_name: &str) -> JResult<(i32, i32)> {
        // Java splits the basename on File.pathSeparator and drops trailing
        // empty pieces. A name consisting entirely of separators has no token.
        let trimmed = file_name.trim_end_matches(':');
        if !file_name.is_empty() && trimmed.is_empty() {
            return Err(exceptions::error(
                "java.lang.ArrayIndexOutOfBoundsException",
                "Index -1 out of bounds for length 0",
            ));
        }
        let invalid = || {
            exceptions::error(
                "picard.PicardException",
                format!(
                    "File name not of the right structure: <filePath>/s_<lane>_<tile>(_pos.txt|_pos.txt.gz|_pos.txt.bz2.locs|.clocs).  File name ({file_name})"
                ),
            )
        };
        let token = trimmed.rsplit(':').next().unwrap_or_default();
        let (lane, tail) = token
            .strip_prefix("s_")
            .and_then(|s| s.split_once('_'))
            .ok_or_else(invalid)?;
        let digits = tail.bytes().take_while(u8::is_ascii_digit).count();
        let (tile, extension) = tail.split_at(digits);
        if lane.is_empty()
            || !lane.bytes().all(|b| b.is_ascii_digit())
            || tile.is_empty()
            || !valid_extension(extension)
        {
            return Err(invalid());
        }
        let integer = |text: &str| {
            text.parse::<i32>().map_err(|_| {
                exceptions::error(
                    "java.lang.NumberFormatException",
                    format!("For input string: \"{text}\""),
                )
            })
        };
        Ok((integer(lane)?, integer(tile)?))
    }
}

impl<F> AbstractIlluminaPositionFileReader<F> {
    pub fn get_tile(&self) -> i32 {
        self.tile
    }

    pub fn get_lane(&self) -> i32 {
        self.lane
    }

    pub fn get_file(&self) -> &F {
        &self.file
    }
}

pub trait PositionReader {
    fn next(&mut self) -> Outcome<PositionInfo> {
        if !self.has_next()? {
            return Err(exceptions::error(
                "java.util.NoSuchElementException",
                format!(
                    "No such cluster, cluster count({})",
                    self.make_exception_msg()
                ),
            )
            .into());
        }
        self.unsafe_next_info()
    }

    fn unsafe_next_info(&mut self) -> Outcome<PositionInfo>;
    fn make_exception_msg(&self) -> String;
    fn has_next(&mut self) -> Outcome<bool>;

    fn remove(&self) -> JResult<()> {
        Err(exceptions::without_message(
            "java.lang.UnsupportedOperationException",
        ))
    }
}
