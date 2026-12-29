//! Read-group header checksum. Never iterate alignment records to obtain the digest.
use crate::helpers::{exceptions, hts_records::absolute_reference};
use crate::picard::cmdline::command_line_program::{NativeResult, warn_if_replaced};
use ruhtsjdk::htsjdk::samtools::{SAMUtils, util::IOUtil};
use std::path::Path;

pub const CLASS: &str = "picard.sam.CalculateReadGroupChecksum";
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
        IOUtil::assertFileIsWritable(output)?;
        exceptions::assert_file_opens(input, false)?;
        let inputs = [Some(input), reference].into_iter().flatten();
        warn_if_replaced(inputs, output);
        let reference = absolute_reference(reference.map(Path::new))?;
        let digest = SAMUtils::calculateReadGroupRecordChecksum(path, reference.as_deref())?;
        // FileWriter.write(hashText) has no trailing newline or gzip wrapper.
        std::fs::write(output, &digest).map_err(|e| {
            let message = format!(
                "Could not write the computed hash ({digest}) to the output file: {output}"
            );
            exceptions::caused(
                exceptions::picard_error(message),
                exceptions::file_not_found(output, &e),
            )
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
