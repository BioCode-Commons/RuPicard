//! Port of `picard/arrays/illumina/InfiniumEGTFile.java` (owner: T32A).

use super::infinium_data_file::{Error, IO, Input, PICARD, Parsed};
use std::collections::BTreeSet;

/// Read the EGT header and clusters through the last rsName. Only the
/// ordered scores are consumed by the normalization manifest.
pub(super) fn scores(mut f: Input<'_>) -> Parsed<Vec<f32>> {
    let version = f.int()?;
    f.strings(5)?;
    f.byte()?;
    if version == 2 {
        return Err(Error::Message(IO, "Version '2' unsupported".into()));
    }
    f.string()?;
    let version = f.int()?;
    if version > 9 {
        return Err(Error::number(
            IO,
            "Error. Cannot read file - unknown version %d for gentrain data type",
            version,
        ));
    }
    f.string()?;
    let n = f.count()?;
    for _ in 0..n {
        f.take(5 * 3 * 4)?;
        f.skip(15 * 4);
    }
    let mut scores = vec![];
    for _ in 0..n {
        f.skip(4);
        scores.push(f.float()?);
        f.skip(5);
    }
    for _ in 0..n {
        let size = f.byte()?;
        f.skip(size);
    }
    let mut names = BTreeSet::new();
    for _ in 0..n {
        let name = f.string()?;
        if !names.insert(name.clone()) {
            return Err(Error::Message(
                PICARD,
                format!("Non-unique rsName '{name}' found in cluster file"),
            ));
        }
    }
    Ok(scores)
}
