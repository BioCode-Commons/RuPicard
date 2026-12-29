//! Add header comments without decoding and re-encoding the alignment records.
use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::{NativeResult, check_files, refuse_input};
use ruhtsjdk::htsjdk::samtools::{
    BamFileIoUtils, SamReaderFactory, SortOrder, ValidationStringency,
};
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
        check_files(&[input], Some(output))?;
        refuse_input(&inputs, output)?;
        if input.ends_with(".sam") {
            return Err(
                exceptions::error("picard.PicardException", "SAM files are not supported").into(),
            );
        }
        let mut factory = SamReaderFactory::makeDefault();
        factory.setValidationStringency(ValidationStringency::valueOf(policy)?);
        factory.referenceSequenceNullable(
            crate::helpers::hts_records::absolute_reference(reference.map(Path::new))?.as_deref(),
        )?;
        let mut header = factory.getFileHeader(input)?;
        if index && header.getSortOrder() == SortOrder::coordinate {
            // An index that cannot be written is no error, see `GatherBamFiles::doWork`.
            refuse_input(&inputs, format!("{output}.bai"))?;
        }
        for comment in comments {
            if comment.contains('\n') {
                return Err(exceptions::error(
                    "picard.PicardException",
                    "Comments can not contain a new line",
                )
                .into());
            }
            header.addComment(comment);
        }
        BamFileIoUtils::reheaderBamFileWithOptions(&header, input, output, md5, index)
            .map_err(crate::helpers::exceptions::sam_exception)?;
        Ok(())
    }
}
