//! Port of `picard/reference/NormalizeFasta.java` (owner: T06).

use crate::helpers::{
    hts_fastq::{flag, number},
    hts_intervals::{fasta_write_error, interval_open_error, io_exception, log, unmapped},
    hts_records::{exception, paths},
    hts_records2::sam_error,
};
use crate::picard::{
    cmdline::command_line_program::{Clp, Program},
    picard_exception::throwable_from,
};
use ruhtsjdk::htsjdk::samtools::{Defaults, reference::ReferenceSequenceFileFactory};
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_spi::runtime;
use std::{
    fs::File,
    io::{BufWriter, Write},
};

const CLASS: &str = "picard.reference.NormalizeFasta";
#[derive(Default)]
pub struct NormalizeFasta;

impl<T: Transport> Program<T> for NormalizeFasta {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        // Regular-file preflight excludes all input/output aliases.
        let (input, output) = paths(clp, CLASS)?;
        let truncate = flag(clp, CLASS, "TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE")?;
        let width = number(clp, CLASS, "LINE_LENGTH")?
            .ok_or_else(|| unmapped("LINE_LENGTH"))?
            .unsigned_abs() as usize;
        let ch = &mut *clp.ch;
        let mut reference =
            ReferenceSequenceFileFactory::getReferenceSequenceFileTruncated(input, truncate)
                .map_err(|e| sam_error(ch, &e))?;
        let file = File::create(&output).map_err(|e| interval_open_error(ch, &output, e))?;
        let mut writer = BufWriter::with_capacity(Defaults::NON_ZERO_BUFFER_SIZE as usize, file);
        let body = (|| {
            while let Some(seq) = reference.nextSequence().map_err(|e| sam_error(ch, &e))? {
                let name = seq.getName();
                let bases = seq.getBases();
                writeln!(writer, ">{name}").map_err(|e| fasta_write_error(ch, &output, e))?;
                if bases.is_empty() {
                    log(
                        ch,
                        CLASS,
                        runtime::Level::Warning,
                        &format!("Sequence {name} contains 0 bases."),
                    )?;
                    continue;
                }
                // Picard checks i % LINE_LENGTH starting at the second base.
                if width == 0 && bases.len() > 1 {
                    return Err(exception(
                        ch,
                        "java.lang.ArithmeticException",
                        Some("/ by zero".into()),
                    ));
                }
                for line in bases.chunks(width.max(1)) {
                    writer
                        .write_all(line)
                        .and_then(|()| writer.write_all(b"\n"))
                        .map_err(|e| fasta_write_error(ch, &output, e))?;
                }
            }
            Ok(())
        })();
        if let Err(f) = body {
            // There is no close on a failed sequence in doWork.
            let _ = writer.into_parts();
            return Err(f);
        }
        if let Err(e) = writer.flush() {
            let _ = writer.into_parts();
            return Err(match io_exception(ch, e) {
                Fault::Thrown(t) => {
                    throwable_from(ch, "htsjdk.samtools.util.RuntimeIOException", &t)
                }
                f => f,
            });
        }
        Ok(0)
    }
}
