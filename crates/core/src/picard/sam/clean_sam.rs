use super::abstract_alignment_merger::AbstractAlignmentMerger;
use crate::helpers::hts_records::{self as hts, AlignmentIo, OnInputError};
use crate::picard::cmdline::command_line_program::{Clp, NativeResult, Program};
use ruhtsjdk::htsjdk::samtools::SamReader;
use rupicard_boundary::channel::{Fault, Transport};
const CLASS: &str = "picard.sam.CleanSam";
#[derive(Clone, Copy, Debug, Default)]
pub struct CleanSam;

#[allow(non_snake_case)]
impl CleanSam {
    pub fn doWork(input: &str, output: &str, io: &AlignmentIo) -> NativeResult<()> {
        io.check_conversion(input, output)?;
        let mut config = io.clone();
        if config.policy == "STRICT" {
            config.policy = "LENIENT".to_owned();
        }
        let mut reader = config.reader(input)?;
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        if config.policy == "SILENT"
            && input.ends_with(".bam")
            && output.ends_with(".bam")
            && std::fs::metadata(input).is_ok_and(|m| m.is_file())
        {
            reader.prepare_packed_bam_scan(usize::from(hts::threads().saturating_sub(1).min(2)));
        }
        let writer = io.stream_output(input, output, header);
        let mut iter = None;
        writer.write(OnInputError::PipelineAbandon, |emit| {
            let scan = iter.insert(reader.iterator()?);
            for record in scan.by_ref() {
                let mut rec = record?;
                AbstractAlignmentMerger::createNewCigarsIfMapsOffEndOfReference(&mut rec)?;
                if rec.getReadUnmappedFlag() && rec.getMappingQuality() != 0 {
                    rec.setMappingQuality(0);
                }
                emit(rec)?;
            }
            Ok(())
        })?;
        drop(iter);
        let _ = reader.close();
        Ok(())
    }
}
impl<T: Transport> Program<T> for CleanSam {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let (input, output) = hts::paths(clp, CLASS)?;
        let io = AlignmentIo::from_clp(clp)?;

        Self::doWork(&input, &output, &io)
            .map(|_| 0)
            .map_err(|e| Fault::InvalidInput(e.to_string()))
    }
}
