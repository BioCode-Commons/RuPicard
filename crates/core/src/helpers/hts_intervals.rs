//! Adapters for interval feature readers.

use std::io;

/// AbstractFeatureReader decompresses block-compressed feature streams even
/// when no side index is supplied. Do not infer compression from the first row.
pub(crate) fn open_features(
    input: &str,
) -> crate::picard::cmdline::command_line_program::NativeResult<Box<dyn io::Read>> {
    use ruhtsjdk::htsjdk::samtools::util::IOUtil;
    Ok(if IOUtil::hasBlockCompressedExtension(input) {
        IOUtil::openGzipFileForReading(input)?
    } else {
        IOUtil::openFileForReading(input)?
    })
}
