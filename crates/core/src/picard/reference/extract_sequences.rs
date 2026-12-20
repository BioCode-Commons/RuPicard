//! Port of picard/reference/ExtractSequences.java.
use super::normalize_fasta::write_sequence;
use crate::helpers::hts_fastq::number;
use crate::helpers::hts_records::file;
use crate::picard::cmdline::command_line_program::{Clp, NativeResult, Program, check_files};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use ruhtsjdk::htsjdk::samtools::{
    reference::ReferenceSequenceFileFactory,
    util::{IntervalList, SequenceUtil},
};
use rupicard_boundary::channel::{Fault, Transport};
use std::io::Write;
const CLASS: &str = "picard.reference.ExtractSequences";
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
impl<T: Transport> Program<T> for ExtractSequences {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = file(clp, CLASS, "INTERVAL_LIST")?;
        let output = file(clp, CLASS, "OUTPUT")?;
        let fasta = clp
            .reference_sequence
            .as_ref()
            .ok_or_else(|| Fault::InvalidInput("Missing reference".into()))?
            .to_string_lossy();
        let width = number(clp, CLASS, "LINE_LENGTH")?.unwrap_or(80);
        Self::doWork(&input, &output, &fasta, width)
            .map(|_| 0)
            .map_err(|e| Fault::InvalidInput(e.to_string()))
    }
}
