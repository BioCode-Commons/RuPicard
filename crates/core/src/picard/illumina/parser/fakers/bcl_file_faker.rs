//! Port of `picard/illumina/parser/fakers/BclFileFaker.java` (owner: T33A).

use super::super::readers::m_map_backed_iterator_factory::ByteBuffer;
use super::file_faker::{FakerState, FileFaker, int_buffer};
use rupicard_jdk::java::lang::throwable::JResult;

#[derive(Debug, Default)]
pub struct BclFileFaker {
    state: FakerState,
}

#[allow(non_snake_case)]
impl FileFaker for BclFileFaker {
    fn state(&self) -> &FakerState {
        &self.state
    }
    fn state_mut(&mut self) -> &mut FakerState {
        &mut self.state
    }
    fn fakeFile(&mut self, buffer: Option<&mut ByteBuffer>) -> JResult<()> {
        let buffer = int_buffer(buffer)?;
        buffer.put_int(self.state.size)?;
        // Decrement after each successful write. A buffer overflow leaves
        // the unconsumed byte count in the object.
        while self.state.size > 0 {
            buffer.put(0)?;
            self.state.size -= 1;
        }
        Ok(())
    }
    fn addLeadingZeros(&self) -> bool {
        false
    }
    fn bufferSize(&self) -> JResult<i32> {
        Ok(self.state.size.wrapping_add(4))
    }
}
