//! Port of `picard/illumina/parser/fakers/PosFileFaker.java` (owner: T33A).

use super::super::readers::m_map_backed_iterator_factory::ByteBuffer;
use super::file_faker::{FakerState, FileFaker, put_bytes};
use rupicard_jdk::java::lang::throwable::JResult;
const TEXT: &[u8] = b"102.0\t303.3\n";
#[derive(Debug, Default)]
pub struct PosFileFaker {
    state: FakerState,
}

#[allow(non_snake_case)]
impl FileFaker for PosFileFaker {
    fn state(&self) -> &FakerState {
        &self.state
    }
    fn state_mut(&mut self) -> &mut FakerState {
        &mut self.state
    }
    fn fakeFile(&mut self, buffer: Option<&mut ByteBuffer>) -> JResult<()> {
        put_bytes(buffer, TEXT)
    }
    fn addLeadingZeros(&self) -> bool {
        false
    }
    fn bufferSize(&self) -> JResult<i32> {
        Ok(TEXT.len() as i32)
    }
}
