//! Port of `picard/illumina/parser/fakers/BciFileFaker.java` (owner: T33A).

use super::super::readers::m_map_backed_iterator_factory::ByteBuffer;
use super::file_faker::{
    FakerState, FileFaker, allocate, create, expected_tiles, int_buffer, tile_count, write_index,
};
use crate::helpers::exceptions::null;
use rupicard_jdk::java::lang::throwable::JResult;
use std::path::Path;
#[derive(Debug, Default)]
pub struct BciFileFaker {
    state: FakerState,
}

#[allow(non_snake_case)]
impl FileFaker for BciFileFaker {
    fn state(&self) -> &FakerState {
        &self.state
    }
    fn state_mut(&mut self) -> &mut FakerState {
        &mut self.state
    }
    fn fakeFile(&mut self, buffer: Option<&mut ByteBuffer>) -> JResult<()> {
        let tiles = self.state.tiles.as_deref().ok_or_else(|| {
            null(r#"Cannot invoke "java.util.List.iterator()" because "this.tiles" is null"#)
        })?;
        let mut buffer = buffer;
        for tile in tiles {
            let tile = tile.ok_or_else(|| {
                null(r#"Cannot invoke "java.lang.Integer.intValue()" because "tile" is null"#)
            })?;
            let b = int_buffer(buffer.as_deref_mut())?;
            b.put_int(tile)?;
            b.put_int(1)?;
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
impl BciFileFaker {
    pub fn fakeBciFile(
        &mut self,
        path: Option<&Path>,
        tiles: Option<Vec<Option<i32>>>,
    ) -> JResult<()> {
        self.state.tiles = tiles;
        let file = create(path)?;
        let n = self.state.tiles.as_ref().ok_or_else(expected_tiles)?.len() as i32;
        let mut buffer = allocate(n.wrapping_mul(8))?;
        self.fakeFile(Some(&mut buffer))?;
        write_index(file, &mut buffer)
    }
}
