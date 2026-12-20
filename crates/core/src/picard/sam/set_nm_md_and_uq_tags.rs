//! Port of Picard's SetNmMdAndUqTags.
use super::abstract_alignment_merger::AbstractAlignmentMerger;
use crate::helpers::{
    hts_records::{self as hts, AlignmentIo},
    hts_records2::flag,
};
use crate::picard::cmdline::command_line_program::{Clp, NativeResult, Program};
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord, SamReader, SortOrder, reference::ReferenceSequenceFileWalker,
};
use rupicard_boundary::channel::{Fault, Transport};

const CLASS: &str = "picard.sam.SetNmMdAndUqTags";
#[derive(Default)]
pub struct SetNmMdAndUqTags;

#[allow(non_snake_case)]
impl SetNmMdAndUqTags {
    pub const fn requiresReference() -> bool {
        true
    }
    pub fn doWork(
        input: &str,
        output: &str,
        io: &AlignmentIo,
        bisulfite: bool,
        only_uq: bool,
    ) -> NativeResult<()> {
        let reference = io
            .reference
            .as_deref()
            .ok_or("REFERENCE_SEQUENCE is required")?;
        io.check(input, output)?;
        let mut reader = io.reader(input)?;
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let order = header.getSortOrder();
        if order != SortOrder::coordinate {
            return Err(format!(
                "Input must be coordinate-sorted for this program to run. Found: {order}"
            )
            .into());
        }
        let mut writer = io.writer(header, true, output)?;
        let mut walker = ReferenceSequenceFileWalker::fromFile(reference)?;
        for item in reader.iterator()? {
            let mut read = item?;
            Self::fixRecord(&mut read, &mut walker, bisulfite, only_uq)?;
            writer.addAlignment(read)?;
        }
        let _ = reader.close();
        writer.close()?;
        Ok(())
    }
    fn fixRecord(
        record: &mut SAMRecord,
        walker: &mut ReferenceSequenceFileWalker<'_>,
        bisulfite: bool,
        only_uq: bool,
    ) -> NativeResult<()> {
        if record.getReadUnmappedFlag() {
            return Ok(());
        }
        if only_uq {
            AbstractAlignmentMerger::fixUq(record, walker, bisulfite)
        } else {
            AbstractAlignmentMerger::fixNmMdAndUq(record, walker, bisulfite)
        }
    }
}
impl<T: Transport> Program<T> for SetNmMdAndUqTags {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let (input, output) = hts::paths(clp, CLASS)?;
        let io = AlignmentIo::from_clp(clp)?;
        let bisulfite = flag(clp, CLASS, "IS_BISULFITE_SEQUENCE")?;
        let only_uq = flag(clp, CLASS, "SET_ONLY_UQ")?;
        Self::doWork(&input, &output, &io, bisulfite, only_uq)
            .map(|_| 0)
            .map_err(|e| Fault::InvalidInput(e.to_string()))
    }
}
