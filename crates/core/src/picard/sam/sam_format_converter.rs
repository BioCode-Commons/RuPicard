use crate::helpers::hts_records::{self as hts, AlignmentIo};
use crate::picard::cmdline::command_line_program::{Clp, NativeResult, Program};
use ruhtsjdk::htsjdk::samtools::SamReader;
use ruhtsjdk::htsjdk::samtools::SortOrder;
use rupicard_boundary::channel::{Fault, Transport};
const CLASS: &str = "picard.sam.SamFormatConverter";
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
        io.check_conversion(input, output)?;
        let mut reader = io.reader(input)?;
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        // Each alignment is consumed once, in input order. Keep the
        // ordinary writer for streams, existing paths and index requests.
        if !create_index
            && !io.index
            && input.ends_with(".bam")
            && output.ends_with(".bam")
            && std::fs::metadata(input).is_ok_and(|m| m.is_file() && m.len() >= 8 * 1024 * 1024)
            && std::fs::symlink_metadata(output)
                .is_err_and(|e| e.kind() == std::io::ErrorKind::NotFound)
            && std::thread::available_parallelism().is_ok_and(|n| n.get() >= 4)
        {
            reader.prepare_bam_inflate_ahead(1);
            let writer = io.stream_output(input, output, header);
            writer.write(hts::OnInputError::PipelineAbandon, |emit| {
                // This iterator shares the read-only BAM scan used for
                // coordinate sorting. It never reorders records itself.
                for record in reader.coordinate_sort_iterator()? {
                    emit(record?)?;
                }
                Ok(())
            })?;
            let _ = reader.close();
            return Ok(());
        }
        let mut writer = io.writer(header, true, output)?;
        if create_index
            && writer
                .getFileHeader()
                .ok_or("Missing output header")?
                .getSortOrder()
                != SortOrder::coordinate
        {
            return Err("Can't CREATE_INDEX unless sort order is coordinate".into());
        }
        for record in reader.iterator()? {
            writer.addAlignment(record?)?;
        }
        let _ = reader.close();
        writer.close()?;
        Ok(())
    }
}
impl<T: Transport> Program<T> for SamFormatConverter {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let (input, output) = hts::paths(clp, CLASS)?;
        let io = AlignmentIo::from_clp(clp)?;

        Self::doWork(&input, &output, &io)
            .map(|_| 0)
            .map_err(|e| Fault::InvalidInput(e.to_string()))
    }
}
