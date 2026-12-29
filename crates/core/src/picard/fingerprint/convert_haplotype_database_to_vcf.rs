//! Port of picard/fingerprint/ConvertHaplotypeDatabaseToVcf.java.
use super::haplotype_map::HaplotypeMap;
use crate::helpers::{exceptions, hts_records::absolute_reference};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files_read_before};
use std::path::Path;
pub struct ConvertHaplotypeDatabaseToVcf;
#[allow(non_snake_case)]
impl ConvertHaplotypeDatabaseToVcf {
    pub fn requiresReference(&self) -> bool {
        true
    }
    pub fn doWork(&self, input: &str, output: &str, reference: &str) -> NativeResult<i32> {
        check_files_read_before(&[input], output)?;
        let map = HaplotypeMap::from_file(Some(Path::new(input)))?;
        let reference = absolute_reference(Some(Path::new(reference)))?.unwrap_or_default();
        if let Err(e) = map.writeAsVcf(Path::new(output), &reference) {
            if exceptions::is_instance(&*e, "java.io.FileNotFoundException") {
                let message = format!("Problem writing haplotype map to {output}");
                return Err(exceptions::caused(exceptions::picard_error(message), e).into());
            }
            return Err(e);
        }
        Ok(0)
    }
}
