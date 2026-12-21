//! Port of `picard/illumina/parser/fakers/LocsFileFaker.java` (owner: T33A).

use super::super::readers::m_map_backed_iterator_factory::ByteBuffer;
use super::file_faker::{FakerState, FileFaker, int_buffer};
use rupicard_jdk::java::lang::throwable::JResult;

#[derive(Debug, Default)]
pub struct LocsFileFaker {
    state: FakerState,
}

#[allow(non_snake_case)]
impl FileFaker for LocsFileFaker {
    fn state(&self) -> &FakerState {
        &self.state
    }
    fn state_mut(&mut self) -> &mut FakerState {
        &mut self.state
    }
    fn fakeFile(&mut self, buffer: Option<&mut ByteBuffer>) -> JResult<()> {
        let buffer = int_buffer(buffer)?;
        buffer.put_int(1)?;
        buffer.put_float(1.0)?;
        buffer.put_int(1)?;
        buffer.put_float(5.0)?;
        buffer.put_float(5.0)
    }
    fn addLeadingZeros(&self) -> bool {
        false
    }
    fn bufferSize(&self) -> JResult<i32> {
        Ok(32 * 2 + 32 * 3)
    }
}
