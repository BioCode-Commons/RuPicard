//! Port of picard/fingerprint/ConvertHaplotypeDatabaseToVcf.java.
use super::haplotype_map::HaplotypeMap;
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use std::path::Path;
pub struct ConvertHaplotypeDatabaseToVcf;
#[allow(non_snake_case)]
impl ConvertHaplotypeDatabaseToVcf {
    pub fn requiresReference(&self) -> bool {
        true
    }
    pub fn doWork(&self, input: &str, output: &str, reference: &str) -> NativeResult<i32> {
        check_files(&[input], Some(output))?;
        let map = HaplotypeMap::from_file(Some(Path::new(input)))?;
        if let Err(e) = map.writeAsVcf(Path::new(output), Path::new(reference)) {
            if e.to_string().contains("java.io.FileNotFoundException") {
                return Err(format!(
                    "picard.PicardException: Problem writing haplotype map to {output}"
                )
                .into());
            }
            return Err(e);
        }
        Ok(0)
    }
}
