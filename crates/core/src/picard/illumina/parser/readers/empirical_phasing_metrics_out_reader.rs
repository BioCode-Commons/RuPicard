//! Port of `picard/illumina/parser/readers/EmpiricalPhasingMetricsOutReader.java` (owner: T33A).

use super::{
    locs_file_reader::exception,
    m_map_backed_iterator_factory::{
        BinaryFileIterator, ByteBuffer, MMapBackedIteratorFactory as Factory, SharedByteBuffer,
        require_file,
    },
    tile_metrics_out_reader::IlluminaLaneTileCode,
};
use crate::picard::util::unsigned_type_util::u_short_to_int;
use rupicard_jdk::java::lang::throwable::JResult;
use std::path::Path;

const HEADER_SIZE: i32 = 2;
const RECORD_SIZE: i32 = 16;

pub struct EmpiricalPhasingMetricsOutReader {
    bb_iterator: BinaryFileIterator<SharedByteBuffer>,
}

#[allow(non_snake_case)]
impl EmpiricalPhasingMetricsOutReader {
    pub fn new(file: Option<&Path>) -> JResult<Self> {
        // The original consumes the two header bytes without validating either one.
        let bb_iterator =
            Factory::get_byte_buffer_iterator(HEADER_SIZE, RECORD_SIZE, require_file(file)?)?;
        let _ = bb_iterator.get_header_bytes();
        Ok(Self { bb_iterator })
    }
    pub fn hasNext(&self) -> bool {
        self.bb_iterator.has_next()
    }
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> JResult<IlluminaPhasingMetrics> {
        let block = self.bb_iterator.next()?;
        IlluminaPhasingMetrics::new(Some(&mut block.borrow_mut()))
    }
}

#[allow(non_snake_case)]
#[derive(Debug)]
pub struct IlluminaPhasingMetrics {
    pub laneTileCode: IlluminaLaneTileCode,
    pub cycle: i32,
    pub phasingWeight: f32,
    pub prephasingWeight: f32,
}

impl IlluminaPhasingMetrics {
    pub fn new(bb: Option<&mut ByteBuffer>) -> JResult<Self> {
        let bb = bb.ok_or_else(|| {
            exception(
                "java.lang.NullPointerException",
                r#"Cannot invoke "java.nio.ByteBuffer.getShort()" because "bb" is null"#,
            )
        })?;
        Ok(Self {
            laneTileCode: IlluminaLaneTileCode::new(
                u_short_to_int(bb.get_short()?),
                bb.get_int()?,
                0,
            ),
            cycle: u_short_to_int(bb.get_short()?),
            phasingWeight: bb.get_float()?,
            prephasingWeight: bb.get_float()?,
        })
    }
}
