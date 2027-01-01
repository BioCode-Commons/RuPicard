//! Port of picard/reference/ExtractSequences.java.
use super::normalize_fasta::write_sequence;
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use ruhtsjdk::htsjdk::samtools::{
    reference::ReferenceSequenceFileFactory,
    util::{IntervalList, SequenceUtil},
};
use std::io::Write;
#[derive(Default)]
pub struct ExtractSequences;
#[allow(non_snake_case)]
impl ExtractSequences {
    pub fn requiresReference() -> bool {
        true
    }
    pub fn doWork(input: &str, output: &str, fasta: &str, width: i32) -> NativeResult<()> {
        check_files(&[input, fasta], Some(output))?;
        let list = IntervalList::fromFile(input)?;
        let mut reference = ReferenceSequenceFileFactory::getReferenceSequenceFile(fasta)?;
        crate::picard::util::sequence_dictionary_utils::SequenceDictionaryUtils::assertSequenceDictionariesEqual(list.getHeader().getSequenceDictionary().into(),input,reference.getSequenceDictionary(),fasta)?;
        let mut writer = IOUtil::openFileForBufferedWriting(output)?;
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
            )?;
        }
        writer.flush()?;
        writer.get_mut().close()?;
        Ok(())
    }
}
