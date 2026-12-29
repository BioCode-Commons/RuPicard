use super::abstract_alignment_merger::AbstractAlignmentMerger;
use crate::helpers::{
    hts_records::{AlignmentIo, OnInputError},
    progress::{RecordForms, progress_logger},
};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::SamReader;
#[derive(Clone, Copy, Debug, Default)]
pub struct CleanSam;

#[allow(non_snake_case)]
impl CleanSam {
    pub fn doWork(input: &str, output: &str, io: &AlignmentIo) -> NativeResult<()> {
        io.check(input, output)?;
        let mut config = io.clone();
        if config.policy == "STRICT" {
            config.policy = "LENIENT".to_owned();
        }
        let mut reader = config.reader(input)?;
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let mut iter = None;
        let mut progress = progress_logger("CleanSam", 1_000_000, "Processed", "records");
        io.write_records(header, output, OnInputError::Abandon, |emit| {
            let scan = iter.insert(reader.iterator()?);
            for record in scan.by_ref() {
                let mut rec = record?;
                AbstractAlignmentMerger::createNewCigarsIfMapsOffEndOfReference(&mut rec)?;
                if rec.getReadUnmappedFlag() && rec.getMappingQuality() != 0 {
                    rec.setMappingQuality(0);
                }
                progress.addAndRecord(rec, &mut *emit)?;
            }
            Ok(())
        })?;
        drop(iter);
        let _ = reader.close();
        Ok(())
    }
}
