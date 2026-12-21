//! Port of `picard/illumina/parser/fakers/MultiTileBclFileFaker.java` (owner: T33A).

use super::super::readers::m_map_backed_iterator_factory::ByteBuffer;
use super::super::tile_index::TileIndex;
use super::file_faker::{
    FakerState, FileFaker, Output, allocate, index_tiles, int_buffer, tile_count,
};
use rupicard_jdk::java::lang::throwable::JResult;
use std::path::Path;
#[derive(Debug, Default)]
pub struct MultiTileBclFileFaker {
    state: FakerState,
}

#[allow(non_snake_case)]
impl FileFaker for MultiTileBclFileFaker {
    fn state(&self) -> &FakerState {
        &self.state
    }
    fn state_mut(&mut self) -> &mut FakerState {
        &mut self.state
    }
    fn fakeFile(&mut self, buffer: Option<&mut ByteBuffer>) -> JResult<()> {
        let buffer = int_buffer(buffer)?;
        buffer.put_int(1)?;
        for _ in 0..self.state.size {
            buffer.put(0)?;
        }
        Ok(())
    }
    fn addLeadingZeros(&self) -> bool {
        false
    }
    fn bufferSize(&self) -> JResult<i32> {
        Ok(self
            .state
            .size
            .wrapping_sub(32)
            .wrapping_mul(tile_count(&self.state)?)
            .wrapping_add(32))
    }
}

#[allow(non_snake_case)]
impl MultiTileBclFileFaker {
    pub fn fakeMultiTileBclFile(
        &mut self,
        path: Option<&Path>,
        index: Option<&TileIndex>,
    ) -> JResult<()> {
        index_tiles(&mut self.state, index)?;
        let mut output = Output::open(path)?;
        let mut records = index
            .expect("index_tiles checked the non-null index")
            .iterator();
        while records.has_next() {
            let record = records.next_java()?;
            let n = record.get_num_clusters_in_tile();
            let mut buffer = allocate(n.wrapping_add(4))?;
            self.state.size = n;
            self.fakeFile(Some(&mut buffer))?;
            buffer.flip();
            output.write(buffer.array())?;
        }
        output.close()
    }
}
