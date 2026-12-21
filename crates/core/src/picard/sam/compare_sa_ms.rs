//! Port of `picard/sam/CompareSAMs.java` (owner: T22).

use super::util::{
    sam_comparison, sam_comparison_argument_collection::SAMComparisonArgumentCollection,
};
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
        let opts = read_options(clp)?;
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

// The pending CompareSAMs command owns access to its argument carrier.
fn read_options<T: Transport>(
    clp: &mut Clp<'_, T>,
) -> Result<SAMComparisonArgumentCollection, Fault> {
    use rupicard_spi::arguments::{self, Handle, Target};
    let Value::Object { handle, .. } = hts::field(
        clp,
        "picard.sam.CompareSAMs",
        "samComparisonArgumentCollection",
    )?
    else {
        return Err(Fault::Internal("missing comparison arguments".into()));
    };
    let mut get = |field| {
        arguments::field_get(
            clp.ch,
            Target::Object(Handle(handle)),
            "picard.sam.util.SAMComparisonArgumentCollection",
            field,
        )
    };
    let Value::Int(threshold) = get("LOW_MQ_THRESHOLD")? else {
        return Err(Fault::Internal("missing LOW_MQ_THRESHOLD".into()));
    };
    let mut flag = |field| match get(field)? {
        Value::Bool(b) => Ok(b),
        _ => Err(Fault::Internal(format!("missing {field}"))),
    };
    let options = SAMComparisonArgumentCollection {
        LENIENT_HEADER: flag("LENIENT_HEADER")?,
        LENIENT_DUP: flag("LENIENT_DUP")?,
        LENIENT_LOW_MQ_ALIGNMENT: flag("LENIENT_LOW_MQ_ALIGNMENT")?,
        LENIENT_UNKNOWN_MQ_ALIGNMENT: flag("LENIENT_UNKNOWN_MQ_ALIGNMENT")?,
        LOW_MQ_THRESHOLD: threshold,
        COMPARE_MQ: flag("COMPARE_MQ")?,
    };
    runtime::release(clp.ch, handle)?;
    Ok(options)
}
