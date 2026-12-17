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
        // Preflight has already opened a regular file. Picard checks
        // readability outside its catch for the actual tail read.
        IOUtil::assertFileIsReadable(&path).map_err(|e| {
            throwable(
                ch,
                e.className(),
                Some(&JavaString::of(e.getMessage())),
                None,
            )
        })?;
        let Ok(term) = BlockCompressedInputStream::checkTermination(&path) else {
            let mut message = JavaString::of("Exception reading terminator block of file: ");
            message.0.extend(runtime::file_absolute_path(ch, &input)?.0);
            return Err(picard_exception(ch, &message));
        };
        runtime::println(ch, Stream::Err, &Value::str(term.name()))?;
        Ok(if term == FileTermination::DEFECTIVE {
            100
        } else {
            0
        })
    }
}
