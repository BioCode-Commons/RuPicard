//! Port of picard/reference/ExtractSequences.java.
use super::normalize_fasta::{FastaWriter, write_failure, write_sequence};
use crate::helpers::paths::absolute_path;
use crate::picard::cmdline::command_line_program::{
    NativeResult, check_files, check_files_read_before,
};
use ruhtsjdk::htsjdk::samtools::{
    reference::ReferenceSequenceFileFactory,
    util::{IOUtil, IntervalList, SequenceUtil},
};
#[derive(Default)]
pub struct ExtractSequences;
#[allow(non_snake_case)]
impl ExtractSequences {
    pub fn requiresReference() -> bool {
        true
    }
    pub fn doWork(input: &str, output: &str, fasta: &str, width: i32) -> NativeResult<()> {
        check_files_read_before(&[input], output)?;
        check_files(&[fasta], Some(output))?;
        let list = IntervalList::fromFile(input)?;
        let mut reference =
            ReferenceSequenceFileFactory::getReferenceSequenceFile(IOUtil::absolutePath(fasta)?)?;
        crate::picard::util::sequence_dictionary_utils::SequenceDictionaryUtils::assertSequenceDictionariesEqual(
            list.getHeader().getSequenceDictionary().into(),
            &absolute_path(input.as_ref()).to_string_lossy(),
            reference.getSequenceDictionary()?,
            &absolute_path(fasta.as_ref()).to_string_lossy(),
        )?;
        let mut writer = FastaWriter::open(output)?;
        for interval in list.iterator() {
            let mut seq = reference
                .getSubsequenceAtLocation(interval)?
                .ok_or("Missing sequence")?;
            if interval.isNegativeStrand() {
                SequenceUtil::reverseComplementInPlace(seq.getBasesMut());
            }
            write_sequence(
                &mut writer,
                interval.getName().unwrap_or("null"),
                seq.getBases(),
                width,
                true,
            )
            .map_err(|e| write_failure(output, e))?;
        }
        writer
            .check()
            .map_err(|e| write_failure(output, e.into()))?;
        Ok(writer.finish()?)
    }
}
