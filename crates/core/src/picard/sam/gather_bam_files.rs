//! Gather complete inputs in order, keeping the first header.
use crate::helpers::hts_records::AlignmentIo;
use crate::picard::cmdline::command_line_program::{NativeResult, check_files, check_output_alias};
use ruhtsjdk::htsjdk::samtools::{
    BamFileIoUtils, SamReader, SamReaderFactory, ValidationStringency, util::IOUtil,
};
use std::path::{Path, PathBuf};

#[derive(Default)]
pub struct GatherBamFiles;

#[allow(non_snake_case)]
impl GatherBamFiles {
    pub fn doWork(inputs: &[String], output: &str, io: &AlignmentIo) -> NativeResult<()> {
        let files = IOUtil::unrollFiles(inputs, &[".bam", ".sam", ".cram"])?;
        let names = files
            .iter()
            .map(|p| p.to_str().ok_or("Non-UTF8 input path"))
            .collect::<Result<Vec<_>, _>>()?;
        check_files(&names, Some(output))?;
        if Self::determineBlockCopyingStatus(&files) {
            if io.md5 {
                check_output_alias(&names, &format!("{output}.md5"))?;
            }
            if io.index {
                let index = Path::new(output).with_extension("bai");
                check_output_alias(&names, index.to_str().ok_or("Non-UTF8 index path")?)?;
            }
            BamFileIoUtils::gatherWithBlockCopying(&files, output, io.index, io.md5)?;
        } else {
            if io.md5 {
                check_files(&names, Some(&format!("{output}.md5")))?;
            }
            Self::gatherNormally(&names, output, io)?;
        }
        Ok(())
    }
    fn determineBlockCopyingStatus(inputs: &[PathBuf]) -> bool {
        inputs.iter().all(|p| BamFileIoUtils::isBamFile(Some(p)))
    }
    fn gatherNormally(inputs: &[&str], output: &str, io: &AlignmentIo) -> NativeResult<()> {
        let mut factory = SamReaderFactory::makeDefault();
        factory.setValidationStringency(ValidationStringency::valueOf(&io.policy)?);
        factory.referenceSequenceNullable(io.reference.as_deref())?;
        let header = factory.getFileHeader(inputs.first().ok_or("No input files")?)?;
        let mut writer = io.writer(header, true, output)?;
        for input in inputs {
            let mut reader = io.reader(input)?;
            for item in reader.iterator()? {
                writer.addAlignment(item?)?;
            }
            let _ = reader.close();
        }
        writer.close()?;
        Ok(())
    }
}

#[test]
fn block_copy_requires_all_bam_names() {
    let mut files = vec![PathBuf::from("a.bam"), PathBuf::from("b.bam")];
    assert!(GatherBamFiles::determineBlockCopyingStatus(&files));
    files.push(PathBuf::from("c.sam"));
    assert!(!GatherBamFiles::determineBlockCopyingStatus(&files));
}
