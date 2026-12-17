//! Port of `picard/reference/ExtractSequences.java` (owner: T06).

use crate::helpers::{
    hts_fastq::number,
    hts_intervals::{fasta_write_error, interval_open_error, unmapped},
    hts_records::{exception, file},
    hts_records2::sam_error,
};
use crate::picard::{
    cmdline::command_line_program::{Clp, Program},
    picard_exception::picard_exception_from,
};
use ruhtsjdk::htsjdk::samtools::{
    Defaults,
    reference::ReferenceSequenceFileFactory,
    util::{IntervalList, SequenceUtil},
};
use rupicard_boundary::{
    channel::{Fault, Transport},
    wire::JavaString,
};
use rupicard_spi::{bytes, runtime};
use std::{
    fs::File,
    io::{BufWriter, Write},
};

const CLASS: &str = "picard.reference.ExtractSequences";
#[derive(Default)]
pub struct ExtractSequences;

impl<T: Transport> Program<T> for ExtractSequences {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = file(clp, CLASS, "INTERVAL_LIST")?;
        let fasta = clp
            .reference_sequence
            .clone()
            .ok_or_else(|| unmapped("REFERENCE_SEQUENCE"))?;
        let output = file(clp, CLASS, "OUTPUT")?;
        let width = number(clp, CLASS, "LINE_LENGTH")?
            .ok_or_else(|| unmapped("LINE_LENGTH"))?
            .unsigned_abs() as usize;
        let ch = &mut *clp.ch;
        bytes::assert_file_is_writable(ch, &JavaString::of(&output))?;
        let list = IntervalList::fromFile(&input)
            .map_err(|e| crate::helpers::hts_intervals::input_error(ch, e))?;
        let mut reference =
            ReferenceSequenceFileFactory::getReferenceSequenceFile(fasta.to_string_lossy())
                .map_err(|e| sam_error(ch, &e))?;
        let left = runtime::file_absolute_path(ch, &JavaString::of(&input))?;
        let right = runtime::file_absolute_path(ch, &fasta)?;
        if let Err(e) = SequenceUtil::assertSequenceDictionariesEqual(
            list.getHeader().getSequenceDictionary(),
            reference.getSequenceDictionary(),
        ) {
            let fault = exception(ch, e.className(), Some(e.getMessage()));
            let Fault::Thrown(t) = fault else {
                return Err(fault);
            };
            if !runtime::token_instanceof(
                ch,
                t.id,
                "htsjdk.samtools.util.SequenceUtil$SequenceListsDifferException",
            )? {
                return Err(Fault::Thrown(t));
            }
            let msg = JavaString::of(&format!(
                "Sequence dictionary for ({left}) does not match sequence dictionary for ({right})"
            ));
            return Err(picard_exception_from(ch, &msg, &t));
        }
        let file = File::create(&output).map_err(|e| interval_open_error(ch, &output, e))?;
        let mut writer = BufWriter::with_capacity(Defaults::NON_ZERO_BUFFER_SIZE as usize, file);
        let body = (|| {
            for i in list.iterator() {
                let mut seq = reference
                    .getSubsequenceAtLocation(i)
                    .map_err(|e| sam_error(ch, &e))?
                    .ok_or_else(|| unmapped("missing sequence"))?;
                let bases = seq.getBasesMut();
                if i.isNegativeStrand() {
                    SequenceUtil::reverseComplementInPlace(bases);
                }
                let name = i
                    .getName()
                    .ok_or_else(|| unmapped("missing interval name"))?;
                writeln!(writer, ">{name}").map_err(|e| fasta_write_error(ch, &output, e))?;
                if width == 0 && bases.len() > 1 {
                    return Err(exception(
                        ch,
                        "java.lang.ArithmeticException",
                        Some("/ by zero".into()),
                    ));
                }
                for (n, line) in bases.chunks(width.max(1)).enumerate() {
                    if n > 0 {
                        writer
                            .write_all(b"\n")
                            .map_err(|e| fasta_write_error(ch, &output, e))?;
                    }
                    writer
                        .write_all(line)
                        .map_err(|e| fasta_write_error(ch, &output, e))?;
                }
                writer
                    .write_all(b"\n")
                    .map_err(|e| fasta_write_error(ch, &output, e))?;
            }
            Ok(())
        })();
        // CloserUtil closes only on success and ignores IOException.
        if body.is_ok() {
            let _ = writer.flush();
        }
        let _ = writer.into_parts();
        body.map(|()| 0)
    }
}
