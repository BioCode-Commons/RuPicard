//! Port of `picard/sam/CheckTerminatorBlock.java` (owner: T01).

use ruhtsjdk::htsjdk::samtools::util::{BlockCompressedInputStream, FileTermination, IOUtil};
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::arguments::{self, Target};
use rupicard_spi::runtime::{self, Stream};

use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::{picard_exception, throwable};

const CLASS: &str = "picard.sam.CheckTerminatorBlock";

#[derive(Default)]
pub struct CheckTerminatorBlock;

/// A bad BGZF tail is a valid result. Input failures are separate errors.
#[derive(Debug)]
pub enum CheckError {
    Unreadable { class: String, message: String },
    Read(std::io::Error),
}

#[allow(non_snake_case)]
impl CheckTerminatorBlock {
    /// Shared by the standalone executable and the original service adapter.
    pub fn doWork(path: &str) -> Result<(&'static str, i32), CheckError> {
        IOUtil::assertFileIsReadable(path).map_err(|e| CheckError::Unreadable {
            class: e.className().to_owned(),
            message: e.getMessage().to_owned(),
        })?;
        let term = BlockCompressedInputStream::checkTermination(path).map_err(CheckError::Read)?;
        let code = if term == FileTermination::DEFECTIVE {
            100
        } else {
            0
        };
        Ok((term.name(), code))
    }
}

impl<T: Transport> Program<T> for CheckTerminatorBlock {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let ch = &mut *clp.ch;
        let Value::File(input) =
            arguments::field_get(ch, Target::Object(clp.carrier), CLASS, "INPUT")?
        else {
            return Err(Fault::Internal("expected File INPUT".into()));
        };
        let path = input
            .to_string_exact()
            .ok_or_else(|| Fault::Internal("invalid INPUT encoding".into()))?;
        let (name, code) = match Self::doWork(&path) {
            Ok(result) => result,
            Err(CheckError::Unreadable { class, message }) => {
                return Err(throwable(ch, &class, Some(&JavaString::of(&message)), None));
            }
            Err(CheckError::Read(_)) => {
                let mut message = JavaString::of("Exception reading terminator block of file: ");
                message.0.extend(runtime::file_absolute_path(ch, &input)?.0);
                return Err(picard_exception(ch, &message));
            }
        };
        runtime::println(ch, Stream::Err, &Value::str(name))?;
        Ok(code)
    }
}
