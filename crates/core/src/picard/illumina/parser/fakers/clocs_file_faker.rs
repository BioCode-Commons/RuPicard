//! Port of `picard/illumina/parser/fakers/ClocsFileFaker.java` (owner: T33A).

use super::super::readers::m_map_backed_iterator_factory::ByteBuffer;
use super::file_faker::{FakerState, FileFaker};
use crate::helpers::exceptions::null;
use rupicard_jdk::java::lang::throwable::JResult;

#[derive(Debug, Default)]
pub struct ClocsFileFaker {
    state: FakerState,
}

#[allow(non_snake_case)]
impl FileFaker for ClocsFileFaker {
    fn state(&self) -> &FakerState {
        &self.state
    }
    fn state_mut(&mut self) -> &mut FakerState {
        &mut self.state
    }
    fn fakeFile(&mut self, buffer: Option<&mut ByteBuffer>) -> JResult<()> {
        let buffer = buffer.ok_or_else(|| {
            null(r#"Cannot invoke "java.nio.ByteBuffer.put(byte)" because "buffer" is null"#)
        })?;
        buffer.put(1)?;
        buffer.put_int(1)?;
        buffer.put(1)?;
        buffer.put(5)?;
        buffer.put(5)
    }
    fn addLeadingZeros(&self) -> bool {
        false
    }
    fn bufferSize(&self) -> JResult<i32> {
        Ok(32 + 8 * 4)
    }
}
