//! Port of `picard/illumina/CheckIlluminaDirectory.java` (owner: T33B).

use crate::helpers::{
    hts_fastq,
    hts_illumina::{Lane, info, read},
    hts_records::{field, file},
    hts_runfolder::{INTEROP, expected},
};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use rupicard_boundary::{
    channel::{Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{bytes, runtime};
use std::path::Path;

const CLASS: &str = "picard.illumina.CheckIlluminaDirectory";

#[derive(Default)]
pub struct CheckIlluminaDirectory;

fn length(path: &Path) -> Result<u64, Fault> {
    path.metadata()
        .ok()
        .filter(|m| m.is_file() && m.len() > 0)
        .map(|m| m.len())
        .ok_or_else(|| Fault::Internal(format!("preflighted file changed: {}", path.display())))
}

// The launcher excludes partial lanes before starting Picard. No missing
// types can reach the identity-sensitive HashSet in verifyLane.
fn verify(base: &str, tiles: &[u32], cycles: u32, pf_only: bool) -> Result<(), Fault> {
    let lane = Lane::new(base)?;
    if lane.tiles != tiles {
        return Err(Fault::Internal("tile set changed after preflight".into()));
    }
    for tile in tiles {
        length(&lane.path.join(format!("s_1_{tile}.filter")))?;
        if pf_only {
            continue;
        }
        length(&lane.path.join(format!("../../L001/s_1_{tile}.clocs")))?;
        let mut first = None;
        for i in 1..=cycles {
            let path = lane.path.join(format!("C{i}.1/s_1_{tile}.bcl"));
            if path.exists() {
                let n = length(&path)?;
                if first.replace(n).is_some_and(|old| old != n) {
                    return Err(Fault::Internal("cycle size changed after preflight".into()));
                }
            } else {
                length(&path.with_extension("bcl.gz"))?;
            }
        }
    }
    Ok(())
}

impl<T: Transport> Program<T> for CheckIlluminaDirectory {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        let base = file(clp, CLASS, "BASECALLS_DIR")?;
        bytes::assert_directory_is_readable(clp.ch, &JavaString::of(&base))?;
        Ok(None)
    }
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let base = file(clp, CLASS, "BASECALLS_DIR")?;
        let cycles = match hts_fastq::text(clp, CLASS, "READ_STRUCTURE")?.as_deref() {
            Some("25T8B25T") => 58,
            Some("125T125T") => 250,
            _ => return Err(Fault::Internal("unexpected read structure".into())),
        };
        let pf_only = matches!(field(clp,CLASS,"DATA_TYPES")?,Value::List(v) if !v.is_empty());
        let absolute =
            runtime::file_absolute_path(clp.ch, &JavaString::of(&base))?.to_string_lossy();
        info(
            clp.ch,
            CLASS,
            &format!("Checking lanes(1 in basecalls directory ({absolute})\n"),
        )?;
        let list = |numbers: Vec<u32>| {
            numbers
                .iter()
                .map(u32::to_string)
                .collect::<Vec<_>>()
                .join(", ")
        };
        info(
            clp.ch,
            CLASS,
            &format!("Expected cycles: {}", list((1..=cycles).collect())),
        )?;
        let dir = Path::new(&absolute);
        bytes::assert_directory_is_readable(
            clp.ch,
            &JavaString::of(&dir.join("L001").to_string_lossy()),
        )?;
        let path = dir
            .ancestors()
            .nth(3)
            .ok_or_else(|| Fault::Internal("no run folder".into()))?
            .join(INTEROP);
        bytes::assert_file_is_readable(clp.ch, &JavaString::of(&path.to_string_lossy()))?;
        let tiles = expected(&read(clp.ch, &path)?).map_err(Fault::Internal)?;
        info(clp.ch, CLASS, "Checking lane 1")?;
        info(
            clp.ch,
            CLASS,
            &format!("Expected tiles: {}", list(tiles.clone())),
        )?;
        verify(&base, &tiles, cycles, pf_only)?;
        info(clp.ch, CLASS, "Lane 1 SUCCEEDED ")?;
        info(
            clp.ch,
            CLASS,
            "SUCCEEDED!  All required files are present and non-empty.",
        )?;
        Ok(0)
    }
}
