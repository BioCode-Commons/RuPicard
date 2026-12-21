//! Port of `picard/illumina/parser/fakers/MultiTileLocsFileFaker.java` (owner: T33A).

use super::super::readers::m_map_backed_iterator_factory::ByteBuffer;
use super::file_faker::{FakerState, FileFaker, int_buffer, tile_count};
use rupicard_jdk::java::lang::throwable::JResult;

#[derive(Debug, Default)]
pub struct MultiTileLocsFileFaker {
    state: FakerState,
}

#[allow(non_snake_case)]
impl FileFaker for MultiTileLocsFileFaker {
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
        for i in 0..tile_count(&self.state)? {
            let coordinate = 5.0 + (i as f32) * 0.5;
            buffer.put_float(coordinate)?;
            buffer.put_float(coordinate)?;
        }
        Ok(())
    }
    fn addLeadingZeros(&self) -> bool {
        false
    }
    fn bufferSize(&self) -> JResult<i32> {
        Ok(32_i32
            .wrapping_mul(tile_count(&self.state)?)
            .wrapping_add(96))
    }
}
