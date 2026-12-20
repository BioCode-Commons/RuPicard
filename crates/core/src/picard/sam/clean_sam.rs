use super::abstract_alignment_merger::AbstractAlignmentMerger;
use crate::helpers::hts_records::{self as hts, AlignmentIo};
use crate::picard::cmdline::command_line_program::{Clp, NativeResult, Program};
use ruhtsjdk::htsjdk::samtools::SamReader;
use rupicard_boundary::channel::{Fault, Transport};
const CLASS: &str = "picard.sam.CleanSam";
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
        let mut writer = io.writer(header, true, output)?;
        let mut iter = reader.iterator()?;
        for record in iter.by_ref() {
            let mut rec = record?;
            AbstractAlignmentMerger::createNewCigarsIfMapsOffEndOfReference(&mut rec)?;
            if rec.getReadUnmappedFlag() && rec.getMappingQuality() != 0 {
                rec.setMappingQuality(0);
            }
            writer.addAlignment(rec)?;
        }
        writer.close()?;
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
