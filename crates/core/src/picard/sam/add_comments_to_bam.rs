//! Port of `picard/sam/AddCommentsToBam.java` (owner: T01).

use ruhtsjdk::htsjdk::samtools::{
    BamFileIoUtils, SAMException, SamReaderFactory, ValidationStringency,
    util::BlockCompressedOutputStream,
};
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;

use crate::helpers::hts_records as hts;
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;

const CLASS: &str = "picard.sam.AddCommentsToBam";

#[derive(Clone, Copy, Debug, Default)]
pub struct AddCommentsToBam;

impl<T: Transport> Program<T> for AddCommentsToBam {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        let (input, output) = hts::paths(clp, CLASS)?;
        if input.ends_with(".sam") {
            return Err(picard_exception(
                clp.ch,
                &JavaString::of("SAM files are not supported"),
            ));
        }
        let policy =
            ValidationStringency::valueOf(&opts.validation_stringency).map_err(Fault::Internal)?;
        let mut header = SamReaderFactory::makeDefault()
            .setValidationStringency(policy)
            .getFileHeader(&input)
            .map_err(|e| hts::exception(clp.ch, e.className(), e.getMessage()))?;
        let Value::List(comments) = hts::field(clp, CLASS, "COMMENT")? else {
            return Err(Fault::Internal("missing COMMENT list".into()));
        };
        for item in comments {
            let Value::Str(comment) = item else {
                return Err(Fault::Internal("non-string COMMENT".into()));
            };
            let comment = comment
                .to_string_exact()
                .ok_or_else(|| Fault::Internal("invalid COMMENT".into()))?;
            if comment.contains('\n') {
                return Err(picard_exception(
                    clp.ch,
                    &JavaString::of("Comments can not contain a new line"),
                ));
            }
            header.addComment(&comment);
        }
        if !opts.use_jdk_deflater {
            crate::helpers::hts_svc::reheader(clp.ch, &header, &input, &output, &opts)?;
            return Ok(0);
        }
        // This API uses the process default for the header and the remainder
        // of its last block. It copies subsequent compressed blocks unchanged.
        let old = BlockCompressedOutputStream::getDefaultCompressionLevel();
        BlockCompressedOutputStream::setDefaultCompressionLevel(opts.compression_level)
            .map_err(Fault::Internal)?;
        let result = BamFileIoUtils::reheaderBamFileWithOptions(
            &header,
            &input,
            &output,
            opts.create_md5_file,
            opts.create_index,
        );
        BlockCompressedOutputStream::setDefaultCompressionLevel(old).map_err(Fault::Internal)?;
        if let Err(error) = result {
            if let Some(sam) = error
                .get_ref()
                .and_then(|e| e.downcast_ref::<SAMException>())
            {
                return Err(hts::exception(
                    clp.ch,
                    sam.getClassName(),
                    sam.getMessage().map(str::to_owned),
                ));
            }
            return Err(hts::exception(
                clp.ch,
                "htsjdk.samtools.util.RuntimeIOException",
                Some(error.to_string()),
            ));
        }
        hts::log_deflater(clp.ch)?;
        Ok(0)
    }
}
