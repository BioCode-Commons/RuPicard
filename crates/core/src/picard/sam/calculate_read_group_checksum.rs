//! Read-group header checksum. Never iterate alignment records to obtain the digest.
use crate::picard::cmdline::command_line_program::{Clp, NativeResult, Program, check_files};
use ruhtsjdk::htsjdk::samtools::SAMUtils;
use rupicard_boundary::{
    channel::{Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::arguments::{self, Target};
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

impl<T: Transport> Program<T> for CalculateReadGroupChecksum {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = file(clp, "INPUT")?
            .ok_or_else(|| Fault::InvalidInput("Missing INPUT".to_string()))?
            .to_string_lossy();
        let output = file(clp, "OUTPUT")?.map(|x| x.to_string_lossy());
        let reference = clp.reference_sequence.as_ref().map(|x| x.to_string_lossy());
        Self::doWork(&input, output.as_deref(), reference.as_deref())
            .map(|_| 0)
            .map_err(|e| Fault::InvalidInput(e.to_string()))
    }
}
fn file<T: Transport>(clp: &mut Clp<'_, T>, name: &str) -> Result<Option<JavaString>, Fault> {
    match arguments::field_get(clp.ch, Target::Object(clp.carrier), CLASS, name)? {
        Value::Null => Ok(None),
        Value::File(path) => Ok(Some(path)),
        v => Err(Fault::Internal(format!("{name} is {v:?}"))),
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
