//! Port of `picard/sam/CheckTerminatorBlock.java` (owner: T01).

use ruhtsjdk::htsjdk::samtools::util::{BlockCompressedInputStream, FileTermination, IOUtil};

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
