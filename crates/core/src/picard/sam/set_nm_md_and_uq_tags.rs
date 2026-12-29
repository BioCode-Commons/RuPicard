//! Port of Picard's SetNmMdAndUqTags.
use super::abstract_alignment_merger::AbstractAlignmentMerger;
use crate::helpers::{exceptions, hts_records::AlignmentIo, progress::progress_logger};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord, SamReader, SortOrder, reference::ReferenceSequenceFileWalker,
};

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
        io.check(input, output)?;
        let mut reader = io.reader(input)?;
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let order = header.getSortOrder();
        if order != SortOrder::coordinate {
            return Err(exceptions::error(
                "htsjdk.samtools.SAMException",
                format!("Input must be coordinate-sorted for this program to run. Found: {order}"),
            )
            .into());
        }
        let mut writer = io.writer(header, true, output)?;
        let progress = progress_logger("SetNmMdAndUqTags", 10_000_000, "Wrote", "records");
        writer.setProgressLogger(Some(Box::new(progress)));
        let reference = io.reference.as_deref().ok_or_else(|| {
            exceptions::null(r#"Cannot invoke "java.nio.file.Path.toUri()" because "path" is null"#)
        })?;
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
