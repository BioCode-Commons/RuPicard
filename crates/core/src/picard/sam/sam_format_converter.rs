//! Port of `picard/sam/SamFormatConverter.java` (owner: T01).

use ruhtsjdk::htsjdk::samtools::{SamReader, SortOrder};
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::wire::JavaString;

use crate::helpers::hts_records as hts;
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;

const CLASS: &str = "picard.sam.SamFormatConverter";

#[derive(Clone, Copy, Debug, Default)]
pub struct SamFormatConverter;

impl<T: Transport> Program<T> for SamFormatConverter {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        let (input, output) = hts::paths(clp, CLASS)?;
        let ch = &mut *clp.ch;
        let mut reader = hts::open(ch, &input, &opts.validation_stringency)?;
        let mut writer = hts::writer(ch, &reader, &output, &opts)?;
        // Picard has no finally here. On an exception the buffers and the
        // unfinished index must be abandoned, even for an existing output.
        let copy = (|| {
            if opts.create_index
                && writer.bam.getFileHeader().map(|h| h.getSortOrder())
                    != Some(SortOrder::coordinate)
            {
                return Err(picard_exception(
                    ch,
                    &JavaString::of("Can't CREATE_INDEX unless sort order is coordinate"),
                ));
            }
            let mut progress = hts::Progress::new(ch)?;
            for record in reader.iterator().map_err(|e| hts::read_error(ch, e))? {
                let record = record.map_err(|e| hts::read_error(ch, e))?;
                progress.add(ch, CLASS, &mut writer, &output, record)?;
            }
            Ok(())
        })();
        if let Err(e) = copy {
            std::mem::forget(writer);
            return Err(e);
        }
        let _ = reader.close(); // CloserUtil
        writer
            .bam
            .close()
            .map_err(|e| hts::write_error(ch, e, &output))?;
        Ok(0)
    }
}
