//! Helper H-TILE (owner: T33A). Donor: `picard/illumina/BasecallsConverter.java`.
//! Members: TILE_NUMBER_COMPARATOR,getTiledFiles.
//! Consumers: T33A,T33B,T33C.

use crate::picard::illumina::parser::parameterized_file_util::{ParameterizedFileUtil, Pattern};
use rupicard_jdk::java::lang::throwable::JResult;
use std::{
    cmp::Ordering,
    path::{Path, PathBuf},
};

/// A prefix follows all its extensions. Ordinary lexicographic comparison
/// applies from the first nonshared digit, including the sign if present.
pub const TILE_NUMBER_COMPARATOR: fn(&i32, &i32) -> Ordering = |x, y| {
    let a = x.to_string();
    let b = y.to_string();
    match a.len().cmp(&b.len()) {
        Ordering::Less if b.starts_with(&a) => Ordering::Greater,
        Ordering::Greater if a.starts_with(&b) => Ordering::Less,
        _ => a.cmp(&b),
    }
};

pub fn get_tiled_files(
    directory: Option<&Path>,
    pattern: Option<&Pattern>,
) -> JResult<Option<Vec<PathBuf>>> {
    ParameterizedFileUtil::getFilesMatchingRegexp(directory, pattern)
}

// Both public spellings share the same directory and pattern checks.
pub use get_tiled_files as getTiledFiles;
