//! Port of `picard/sam/CompareSAMs.java` (owner: T22).

use super::util::{sam_comparison, sam_comparison_argument_collection::Options};
use crate::helpers::hts_records as hts;
use crate::picard::{
    cmdline::command_line_program::{Clp, Program},
    picard_exception::throwable,
};
use ruhtsjdk::htsjdk::samtools::{
    FactorySamReader, SamReader, SamReaderFactory, ValidationStringency,
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::runtime;
use std::path::Path;

const CLASS: &str = "picard.sam.CompareSAMs";

#[derive(Default)]
pub struct CompareSAMs;

impl<T: Transport> Program<T> for CompareSAMs {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let Value::List(files) = hts::field(clp, CLASS, "SAM_FILES")? else {
            return Err(Fault::Internal("missing positional SAM_FILES".into()));
        };
        let [Value::File(left), Value::File(right)] = files.as_slice() else {
            return Err(Fault::Internal("expected two input files".into()));
        };
        let opts = Options::read(clp)?;
        let reference = clp
            .reference_sequence
            .as_ref()
            .map(JavaString::to_string_lossy);
        let mut factory = SamReaderFactory::makeDefault();
        // Two independent BGZF streams and the foreground traversal.
        factory.setUseAsyncIo(hts::threads() >= 3);
        factory
            .setValidationStringency(ValidationStringency::STRICT)
            .referenceSequenceNullable(reference.as_deref().map(Path::new))
            .map_err(|e| hts::exception(clp.ch, e.className(), e.getMessage()))?;
        let result = with_reader(clp, &factory, left, |clp, a| {
            with_reader(clp, &factory, right, |clp, b| {
                let paths = [
                    runtime::file_absolute_path(clp.ch, left)?,
                    runtime::file_absolute_path(clp.ch, right)?,
                ];
                let metric = sam_comparison::compare(clp, a, b, opts)?;
                if let Value::File(output) = hts::field(clp, CLASS, "OUTPUT")? {
                    metric.write(clp, &output, paths)?;
                }
                runtime::println(
                    clp.ch,
                    runtime::Stream::Out,
                    &Value::str(if metric.equal {
                        "SAM files match."
                    } else {
                        "SAM files differ."
                    }),
                )?;
                clp.ch.flush()?;
                Ok(i32::from(!metric.equal))
            })
        });
        wrap_io(clp.ch, result)
    }
}

fn with_reader<T: Transport>(
    clp: &mut Clp<'_, T>,
    factory: &SamReaderFactory,
    path: &JavaString,
    work: impl FnOnce(&mut Clp<'_, T>, &mut FactorySamReader<'static>) -> Result<i32, Fault>,
) -> Result<i32, Fault> {
    let mut reader = factory
        .open(path.to_string_lossy())
        .map_err(|e| hts::exception(clp.ch, e.className(), e.getMessage()))?;
    let result = work(clp, &mut reader);
    if let Err(e) = reader.close() {
        let close = hts::read_error(clp.ch, e);
        match (&result, close) {
            (Err(Fault::Thrown(original)), Fault::Thrown(other)) => {
                runtime::token_suppress(clp.ch, original.id, other.id)?;
                runtime::token_release(clp.ch, other.id)?;
            }
            (Ok(_), fault) => return Err(fault),
            _ => {}
        }
    }
    result
}

fn wrap_io<T: Transport>(ch: &mut Channel<T>, result: Result<i32, Fault>) -> Result<i32, Fault> {
    match result {
        Err(Fault::Thrown(e)) if runtime::token_instanceof(ch, e.id, "java.io.IOException")? => {
            Err(throwable(
                ch,
                "htsjdk.samtools.util.RuntimeIOException",
                Some(&JavaString::of("Error opening file")),
                Some(&e),
            ))
        }
        r => r,
    }
}
