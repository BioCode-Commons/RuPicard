//! Port of `picard/illumina/parser/fakers/BclIndexFaker.java` (owner: T33A).

use super::super::readers::m_map_backed_iterator_factory::ByteBuffer;
use super::super::tile_index::TileIndex;
use super::file_faker::{
    FakerState, FileFaker, allocate, create, index_tiles, int_buffer, tile_count, write_index,
};
use rupicard_jdk::java::lang::throwable::JResult;
use std::path::Path;
#[derive(Debug, Default)]
pub struct BclIndexFaker {
    state: FakerState,
}

#[allow(non_snake_case)]
impl FileFaker for BclIndexFaker {
    fn state(&self) -> &FakerState {
        &self.state
    }
    fn state_mut(&mut self) -> &mut FakerState {
        &mut self.state
    }
    fn fakeFile(&mut self, buffer: Option<&mut ByteBuffer>) -> JResult<()> {
        let buffer = int_buffer(buffer)?;
        buffer.put_int(0)?;
        let n = tile_count(&self.state)?;
        buffer.put_int(n)?;
        for _ in 0..n {
            buffer.put_long(1)?;
        }
        Ok(())
    }
    fn addLeadingZeros(&self) -> bool {
        false
    }
    fn bufferSize(&self) -> JResult<i32> {
        Ok(tile_count(&self.state)?.wrapping_mul(8))
    }
}

#[allow(non_snake_case)]
impl BclIndexFaker {
    pub fn fakeBciFile(&mut self, path: Option<&Path>, index: Option<&TileIndex>) -> JResult<()> {
        index_tiles(&mut self.state, index)?;
        let file = create(path)?;
        // Only the index-specific path reserves space for the header.
        let mut buffer = allocate(self.bufferSize()?.wrapping_add(8))?;
        self.fakeFile(Some(&mut buffer))?;
        write_index(file, &mut buffer)
    }
}
