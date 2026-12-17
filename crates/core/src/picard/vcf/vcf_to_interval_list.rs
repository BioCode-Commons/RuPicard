//! Port of `picard/vcf/VcfToIntervalList.java` (owner: T05).

use std::cell::RefCell;
use std::{fs, io};

use ruhtsjdk::htsjdk::{
    samtools::{
        SAMFileHeader,
        util::{IntervalListWriter, IntervalMergerIterator},
    },
    variant::vcf::{VCFFileReader, VCFReader},
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::arguments::{self, Target};
use rupicard_spi::{bytes, runtime};

use crate::helpers::hts_vcf::{file, read_error};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::{picard_exception_from, throwable};

const CLASS: &str = "picard.vcf.VcfToIntervalList";

#[derive(Default)]
pub struct VcfToIntervalList;

fn write_error<T: Transport>(ch: &mut Channel<T>, e: io::Error) -> Fault {
    match e.kind() {
        io::ErrorKind::FileTooLarge => throwable(
            ch,
            "java.io.IOException",
            Some(&JavaString::of("File too large")),
            None,
        ),
        _ => Fault::Internal(format!("unmapped interval output error: {e}")),
    }
}

// try-with-resources keeps the original error and suppresses a close failure.
fn close<T: Transport>(
    ch: &mut Channel<T>,
    body: Result<(), Fault>,
    closed: Result<(), Fault>,
) -> Result<(), Fault> {
    match (body, closed) {
        (Err(Fault::Thrown(first)), Err(Fault::Thrown(second))) => {
            runtime::token_suppress(ch, first.id, second.id)?;
            Err(Fault::Thrown(first))
        }
        (r, c) => r.and(c),
    }
}

fn convert<T: Transport>(
    ch: &mut Channel<T>,
    reader: &mut VCFFileReader,
    input: &JavaString,
    output: &str,
    include: bool,
    concat: bool,
) -> Result<(), Fault> {
    // Creating the iterator reads the first record before the output opens.
    let vcf_header = reader.getFileHeader().clone();
    let intervals = reader
        .toIntervals(include)
        .map_err(|e| read_error(ch, input, e))?;
    let header = SAMFileHeader::withSequenceDictionary(
        vcf_header
            .getSequenceDictionary()
            .map_err(|e| Fault::Internal(e.to_string()))?
            .unwrap_or_default(),
    );
    let mut writer = IntervalListWriter::withHeader(output, &header)
        .map_err(|e| Fault::Internal(format!("opening interval output: {e}")))?;

    // The merger accepts infallible input. On a failed lookahead it must
    // never emit the accumulated group as if the source had reached EOF.
    let failure = RefCell::new(None);
    let rows = intervals.map_while(|row| match row {
        Ok(interval) => Some(interval),
        Err(e) => {
            failure.replace(Some(e));
            None
        }
    });
    let mut merged = IntervalMergerIterator::new(rows, true, false, concat);
    let result = (|| {
        loop {
            let next = merged.next();
            if let Some(e) = failure.take() {
                return Err(read_error(ch, input, e));
            }
            let Some(interval) = next else { return Ok(()) };
            writer
                .write(&interval.map_err(Fault::Internal)?)
                .map_err(|e| write_error(ch, e))?;
        }
    })();
    let closed = writer.close().map_err(|e| write_error(ch, e));
    match close(ch, result, closed) {
        Err(Fault::Thrown(t)) if runtime::token_instanceof(ch, t.id, "java.io.IOException")? => {
            if fs::rename(output, format!("{output}.incomplete")).is_err() {
                let _ = fs::remove_file(output);
            }
            let message = JavaString::of(
                "Trouble writing IntervalList. Renamed <OUTPUT> to <OUTPUT>.incomplete to avoid misuse.",
            );
            Err(picard_exception_from(ch, &message, &t))
        }
        result => result,
    }
}

impl<T: Transport> Program<T> for VcfToIntervalList {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        // input-regular has already opened INPUT and checked readability.
        let input = file(clp, CLASS, "INPUT")?;
        let output = file(clp, CLASS, "OUTPUT")?;
        bytes::assert_file_is_writable(clp.ch, &output)?;
        let Value::Enum { name, .. } =
            arguments::field_get(clp.ch, Target::Static, CLASS, "VARIANT_ID_METHOD")?
        else {
            return Err(Fault::Internal("VARIANT_ID_METHOD missing".into()));
        };
        let Value::Bool(include) = arguments::field_get(
            clp.ch,
            Target::Object(clp.carrier),
            CLASS,
            "INCLUDE_FILTERED",
        )?
        else {
            return Err(Fault::Internal("INCLUDE_FILTERED missing".into()));
        };
        let mut reader = VCFFileReader::withRequirement(input.to_string_lossy(), false)
            .map_err(|e| read_error(clp.ch, &input, e))?;
        let result = convert(
            clp.ch,
            &mut reader,
            &input,
            &output.to_string_lossy(),
            include,
            name.eq_str("CONCAT_ALL"),
        );
        let closed = reader.close().map_err(|e| read_error(clp.ch, &input, e));
        close(clp.ch, result, closed).map(|()| 0)
    }
}
