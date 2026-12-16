//! Port of `picard/sam/CalculateReadGroupChecksum.java` (owner: S0B).
//!
//! The checksum itself is HTSJDK's and the files are the JVM's: they stay in
//! Java (families 2 and 5). Picard's own part is here: the default output
//! file, the order of the steps, and what becomes of an IOException.

use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::arguments::{self, Target};
use rupicard_spi::bytes::{self, Write};
use rupicard_spi::{reads, runtime};

use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception_from;

/// The class.
pub const CLASS: &str = "picard.sam.CalculateReadGroupChecksum";

const OUTPUT_FILE_EXTENSION: &str = ".read_group_md5";

/// The tool body.
#[derive(Clone, Copy, Debug, Default)]
pub struct CalculateReadGroupChecksum;

/// `getOutputFileName(inputFile)`: the name of the input file, without its
/// directory, and the extension.
pub fn get_output_file_name<T: Transport>(
    ch: &mut Channel<T>,
    input_file: &JavaString,
) -> Result<JavaString, Fault> {
    let mut name = bytes::file_name(ch, input_file)?;
    name.0.extend(OUTPUT_FILE_EXTENSION.encode_utf16());
    Ok(name)
}

/// `doWork()` with `INPUT`, `OUTPUT` and `REFERENCE_SEQUENCE`.
pub fn do_work<T: Transport>(
    ch: &mut Channel<T>,
    input: &JavaString,
    output: Option<JavaString>,
    reference_sequence: Option<&JavaString>,
) -> Result<i32, Fault> {
    let output = match output {
        Some(o) => o,
        None => {
            let parent = bytes::file_parent(ch, input)?;
            let name = get_output_file_name(ch, input)?;
            bytes::file_child(ch, parent.as_ref(), &name)?
        }
    };

    bytes::assert_file_is_writable(ch, &output)?;
    let hash_text = reads::read_group_checksum(ch, input, reference_sequence)?;

    match bytes::write_text(ch, Write::FileWriter, &output, &[&hash_text]) {
        Err(Fault::Thrown(ioe))
            if runtime::token_instanceof(ch, ioe.id, "java.io.IOException")? =>
        {
            // a null getMessage() is concatenated as "null"
            let cause = ioe.message().cloned();
            let message = [
                JavaString::of("Could not write the computed hash ("),
                hash_text,
                JavaString::of(") to the output file: "),
                cause.unwrap_or_else(|| JavaString::of("null")),
            ];
            let message = JavaString(message.into_iter().flat_map(|s| s.0).collect());
            Err(picard_exception_from(ch, &message, &ioe))
        }
        r => r.map(|()| 0),
    }
}

impl<T: Transport> Program<T> for CalculateReadGroupChecksum {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        // INPUT is required, so Barclay never leaves it null
        let Some(input) = file(clp, "INPUT")? else {
            return Err(Fault::Internal("INPUT is null after parsing".to_string()));
        };
        let output = file(clp, "OUTPUT")?;
        let reference = clp.reference_sequence.clone();
        do_work(clp.ch, &input, output, reference.as_ref())
    }
}

/// One of the tool's File arguments, as its `getPath()`.
fn file<T: Transport>(clp: &mut Clp<'_, T>, name: &str) -> Result<Option<JavaString>, Fault> {
    match arguments::field_get(clp.ch, Target::Object(clp.carrier), CLASS, name)? {
        Value::Null => Ok(None),
        Value::File(path) => Ok(Some(path)),
        v => Err(Fault::Internal(format!("{name} is {v:?}"))),
    }
}
