//! Read-group header checksum. Never iterate alignment records to obtain the digest.
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::samtools::SAMUtils;
use std::path::Path;

const OUTPUT_FILE_EXTENSION: &str = ".read_group_md5";
#[derive(Clone, Copy, Debug, Default)]
pub struct CalculateReadGroupChecksum;

#[allow(non_snake_case)]
impl CalculateReadGroupChecksum {
    pub fn getOutputFileName(input_file: &Path) -> NativeResult<String> {
        let name = input_file
            .file_name()
            .and_then(|s| s.to_str())
            .ok_or("Expected an input file name")?;
        Ok(format!("{name}{OUTPUT_FILE_EXTENSION}"))
    }
    pub fn doWork(input: &str, output: Option<&str>, reference: Option<&str>) -> NativeResult<()> {
        let path = Path::new(input);
        let default_path;
        let output = match output {
            Some(explicit) => explicit,
            None => {
                default_path = path.with_file_name(Self::getOutputFileName(path)?);
                default_path.to_str().ok_or("Non-UTF-8 file name")?
            }
        };
        let mut inputs = vec![input];
        inputs.extend(reference);
        check_files(&inputs, Some(output))?;
        let digest = SAMUtils::calculateReadGroupRecordChecksum(path, reference.map(Path::new))?;
        // FileWriter.write(hashText) has no trailing newline or gzip wrapper.
        std::fs::write(output, &digest).map_err(|e| {
            format!("Could not write the computed hash ({digest}) to the output file: {e}")
        })?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn name_appends_to_the_full_basename() {
        assert_eq!(
            CalculateReadGroupChecksum::getOutputFileName(Path::new("dir/file.bam")).unwrap(),
            "file.bam.read_group_md5"
        );
    }
}
