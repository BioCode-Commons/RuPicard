//! Port of `picard/sam/ReplaceSamHeader.java` (owner: T01).

use ruhtsjdk::htsjdk::samtools::{
    BamFileIoUtils, SamReader, SamReaderFactory, ValidationStringency,
};
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::wire::JavaString;
use std::{path::Path, sync::Arc};

use crate::helpers::{hts_records as hts, hts_records2 as bam};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;

const CLASS: &str = "picard.sam.ReplaceSamHeader";

#[derive(Clone, Copy, Debug, Default)]
pub struct ReplaceSamHeader;

impl<T: Transport> Program<T> for ReplaceSamHeader {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        let source = hts::file(clp, CLASS, "HEADER")?;
        let (input, output) = hts::paths(clp, CLASS)?;
        let ch = &mut *clp.ch;
        let policy =
            ValidationStringency::valueOf(&opts.validation_stringency).map_err(Fault::Internal)?;
        let header = SamReaderFactory::makeDefault()
            .setValidationStringency(policy)
            .getFileHeader(source)
            .map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
        if BamFileIoUtils::isBamFile(Some(Path::new(&input))) {
            if !opts.use_jdk_deflater {
                crate::helpers::hts_svc::reheader(ch, &header, &input, &output, &opts)?;
                return Ok(0);
            }
            bam::block_copy(ch, opts.compression_level, || {
                BamFileIoUtils::reheaderBamFileWithOptions(
                    &header,
                    input,
                    output,
                    opts.create_md5_file,
                    opts.create_index,
                )
            })?;
            hts::log_deflater(ch)?;
            return Ok(0);
        }

        // Only the standard record reader ignores the command's stringency.
        let mut reader = hts::pipeline_reader(ch, &input, "SILENT")?;
        let order = reader
            .getFileHeader()
            .ok_or_else(|| Fault::Internal("missing SAM header".into()))?
            .getSortOrder();
        if order != header.getSortOrder() {
            return Err(picard_exception(
                ch,
                &JavaString::of(&format!(
                    "Sort orders of INPUT ({order}) and HEADER ({}) do not agree.",
                    header.getSortOrder()
                )),
            ));
        }
        let header = Arc::new(header);
        let mut writer = hts::writer_with_header(ch, header.clone(), &output, &opts)?;
        let copy = (|| {
            let mut progress = hts::Progress::new(ch)?;
            writer.pipeline(ch, &output, &opts, |ch, writer| {
                for record in reader.iterator().map_err(|e| hts::read_error(ch, e))? {
                    let mut rec = record.map_err(|e| hts::read_error(ch, e))?;
                    rec.setHeader(header.clone())
                        .map_err(|e| bam::record_error(ch, e))?;
                    progress.add(ch, CLASS, writer, &output, rec)?;
                }
                Ok(())
            })?;
            writer.close(ch, &output)
        })();
        if let Err(e) = copy {
            // No finally in standardReheader. Keep pending buffers off disk.
            writer.abandon(ch)?;
            return Err(e);
        }
        let _ = reader.close();
        Ok(0)
    }
}
