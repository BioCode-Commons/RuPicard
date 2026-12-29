//! Port of `picard/sam/CheckTerminatorBlock.java` (owner: T01).

use crate::{helpers::exceptions, picard::cmdline::command_line_program::NativeResult};
use ruhtsjdk::htsjdk::samtools::util::{BlockCompressedInputStream, FileTermination, IOUtil};

#[derive(Default)]
pub struct CheckTerminatorBlock;

#[allow(non_snake_case)]
impl CheckTerminatorBlock {
    /// A bad BGZF tail is a valid result.
    pub fn doWork(path: &str) -> NativeResult<(&'static str, i32)> {
        IOUtil::assertFileIsReadable(path)?;
        let term = BlockCompressedInputStream::checkTermination(path).map_err(|_| {
            let absolute = IOUtil::absolutePath(path).unwrap_or_else(|_| path.into());
            exceptions::picard_error(format!(
                "Exception reading terminator block of file: {}",
                absolute.display()
            ))
        })?;
        let code = if term == FileTermination::DEFECTIVE {
            100
        } else {
            0
        };
        Ok((term.name(), code))
    }
}
