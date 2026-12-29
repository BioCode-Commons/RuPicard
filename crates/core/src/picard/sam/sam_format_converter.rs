use crate::helpers::{
    exceptions,
    hts_records::AlignmentIo,
    progress::{RecordForms, progress_logger},
};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::SamReader;
use ruhtsjdk::htsjdk::samtools::SortOrder;
#[derive(Clone, Copy, Debug, Default)]
pub struct SamFormatConverter;

#[allow(non_snake_case)]
impl SamFormatConverter {
    pub fn doWork(input: &str, output: &str, io: &AlignmentIo) -> NativeResult<()> {
        Self::convert(input, output, io, io.index)
    }
    pub fn convert(
        input: &str,
        output: &str,
        io: &AlignmentIo,
        create_index: bool,
    ) -> NativeResult<()> {
        io.check(input, output)?;
        let mut reader = io.reader(input)?;
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let mut writer = io.writer(header, true, output)?;
        if create_index
            && writer
                .getFileHeader()
                .ok_or("Missing output header")?
                .getSortOrder()
                != SortOrder::coordinate
        {
            return Err(exceptions::error(
                "picard.PicardException",
                "Can't CREATE_INDEX unless sort order is coordinate",
            )
            .into());
        }
        let mut progress = progress_logger("SamFormatConverter", 1_000_000, "Processed", "records");
        for record in reader.iterator()? {
            progress.addAndRecord(record?, |r| writer.addAlignment(r))?;
        }
        let _ = reader.close();
        writer.close()?;
        Ok(())
    }
}
