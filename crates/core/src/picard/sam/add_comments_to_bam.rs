//! Add header comments without decoding and re-encoding the alignment records.
use crate::helpers::hts_records as hts;
use crate::picard::cmdline::command_line_program::{
    Clp, NativeResult, Program, check_files, check_output_alias,
};
use ruhtsjdk::htsjdk::samtools::{
    BamFileIoUtils, SamReaderFactory, ValidationStringency, util::BlockCompressedOutputStream,
};
use rupicard_boundary::{
    channel::{Fault, Transport},
    value::Value,
};
use std::path::Path;

const CLASS: &str = "picard.sam.AddCommentsToBam";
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

impl<T: Transport> Program<T> for AddCommentsToBam {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        let (input, output) = hts::paths(clp, CLASS)?;
        let reference = clp.reference_sequence.as_ref().map(|s| s.to_string_lossy());
        let Value::List(values) = hts::field(clp, CLASS, "COMMENT")? else {
            return Err(Fault::InvalidInput("Missing COMMENT".to_string()));
        };
        let mut comments = Vec::with_capacity(values.len());
        for v in values {
            let Value::Str(s) = v else {
                return Err(Fault::InvalidInput("Non-string COMMENT".to_string()));
            };
            comments.push(
                s.to_string_exact()
                    .ok_or_else(|| Fault::InvalidInput("Invalid COMMENT".to_string()))?,
            );
        }
        let old = BlockCompressedOutputStream::getDefaultCompressionLevel();
        BlockCompressedOutputStream::setDefaultCompressionLevel(opts.compression_level)
            .map_err(Fault::Internal)?;
        let result = Self::doWork(
            &input,
            &output,
            &comments,
            reference.as_deref(),
            &opts.validation_stringency,
            opts.create_md5_file,
            opts.create_index,
        );
        BlockCompressedOutputStream::setDefaultCompressionLevel(old).map_err(Fault::Internal)?;
        result
            .map(|_| 0)
            .map_err(|e| Fault::InvalidInput(e.to_string()))
    }
}
