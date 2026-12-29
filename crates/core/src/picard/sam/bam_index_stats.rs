//! Port of `picard/sam/BamIndexStats.java` (owner: T01).

use crate::helpers::lifecycle::log;
use ruhtsjdk::htsjdk::samtools::BAMIndexMetaData;

#[derive(Default)]
pub struct BamIndexStats;

#[allow(non_snake_case)]
impl BamIndexStats {
    pub fn doWork(input: &str) -> crate::picard::cmdline::command_line_program::NativeResult<()> {
        if input.ends_with(".bai") {
            log("BamIndexStats").warn(["INPUT should be the BAM file name, not its index file"]);
        }
        crate::picard::cmdline::command_line_program::check_files(&[input], None)?;
        BAMIndexMetaData::writeIndexStats(input, crate::helpers::lifecycle::system_out())?;
        Ok(())
    }
}
