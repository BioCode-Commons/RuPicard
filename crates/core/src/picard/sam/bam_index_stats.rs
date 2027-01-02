//! Port of `picard/sam/BamIndexStats.java` (owner: T01).

use ruhtsjdk::htsjdk::samtools::util::{BlockCompressedInputStream, RuntimeIOException};
use ruhtsjdk::htsjdk::samtools::{BAMFileReaderError, BAMIndexMetaData};

#[derive(Default)]
pub struct BamIndexStats;

#[allow(non_snake_case)]
impl BamIndexStats {
    pub fn doWork(input: &str) -> crate::picard::cmdline::command_line_program::NativeResult<()> {
        if input.ends_with(".bai") {
            eprintln!("INPUT should be the BAM file name, not its index file");
        }
        crate::picard::cmdline::command_line_program::check_files(&[input], None)?;
        if let Err(error) = BAMIndexMetaData::writeIndexStats(input, std::io::stdout().lock()) {
            // RuHTSJDK 8ff85f6 wraps both incomplete headers and short BGZF
            // payloads as UnexpectedEof. The original cause distinguishes them.
            if let BAMFileReaderError::Io(io) = &error
                && let Some(wrapper) = io
                    .get_ref()
                    .and_then(|e| e.downcast_ref::<RuntimeIOException>())
                && let Some(cause) = wrapper.getCause()
            {
                let detail = cause.to_string();
                if detail.starts_with(BlockCompressedInputStream::PREMATURE_END_MSG) {
                    return Err(format!("htsjdk.samtools.FileTruncatedException: {detail}").into());
                }
                if detail.starts_with(BlockCompressedInputStream::INCORRECT_HEADER_SIZE_MSG)
                    || detail.starts_with(BlockCompressedInputStream::UNEXPECTED_BLOCK_LENGTH_MSG)
                {
                    return Err(format!(
                        "htsjdk.samtools.util.RuntimeIOException: {error}: {detail}"
                    )
                    .into());
                }
            }
            return Err(format!("{}: {error}", error.className()).into());
        }
        Ok(())
    }
}
