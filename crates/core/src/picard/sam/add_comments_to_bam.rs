//! Add header comments without decoding and re-encoding the alignment records.
use crate::picard::cmdline::command_line_program::{NativeResult, check_files, check_output_alias};
use ruhtsjdk::htsjdk::samtools::{BamFileIoUtils, SamReaderFactory, ValidationStringency};
use std::path::Path;

#[derive(Clone, Copy, Debug, Default)]
pub struct AddCommentsToBam;

#[allow(non_snake_case)]
impl AddCommentsToBam {
    pub fn doWork(
        input: &str,
        output: &str,
        comments: &[String],
        reference: Option<&str>,
        policy: &str,
        md5: bool,
        index: bool,
    ) -> NativeResult<()> {
        let mut inputs = vec![input];
        inputs.extend(reference);
        check_files(&inputs, Some(output))?;
        if input.ends_with(".sam") {
            return Err("SAM files are not supported".into());
        }
        if md5 {
            check_output_alias(&inputs, &format!("{output}.md5"))?;
        }
        if index {
            check_output_alias(&inputs, &format!("{output}.bai"))?;
        }
        let mut factory = SamReaderFactory::makeDefault();
        factory.setValidationStringency(ValidationStringency::valueOf(policy)?);
        factory.referenceSequenceNullable(reference.map(Path::new))?;
        let mut header = factory.getFileHeader(input)?;
        for comment in comments {
            if comment.contains('\n') {
                return Err("Comments can not contain a new line".into());
            }
            header.addComment(comment);
        }
        BamFileIoUtils::reheaderBamFileWithOptions(&header, input, output, md5, index)?;
        Ok(())
    }
}
