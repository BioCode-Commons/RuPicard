//! Port of `picard/illumina/parser/readers/TileMetricsOutReader.java` (owner: T33A).

use super::{
    locs_file_reader::exception,
    m_map_backed_iterator_factory::{
        BinaryFileIterator, ByteBuffer, MMapBackedIteratorFactory as Factory, SharedByteBuffer,
        require_file,
    },
};
use crate::picard::util::unsigned_type_util::{u_byte_to_int, u_int_to_float, u_short_to_int};
use rupicard_jdk::java::lang::{double::floatToString, j_str::JStr, throwable::JResult};
use std::{any::Any, path::Path};

pub struct TileMetricsOutReader {
    bb_iterator: BinaryFileIterator<SharedByteBuffer>,
    density: f32,
    version: TileMetricsVersion,
}

#[allow(non_snake_case)]
impl TileMetricsOutReader {
    pub fn new(file: Option<&Path>) -> JResult<Self> {
        let file = require_file(file)?;
        let id = u_byte_to_int(
            Factory::get_byte_iterator(1, file)?
                .get_header_buffer()
                .get()?,
        );
        let version = TileMetricsVersion::findByKey(id).ok_or_else(|| {
            exception(
                "java.lang.NullPointerException",
                r#"Cannot read field "headerSize" because "this.version" is null"#,
            )
        })?;
        let bb_iterator =
            Factory::get_byte_buffer_iterator(version.header_size, version.record_size, file)?;
        let mut header = bb_iterator.get_header_buffer();
        let actual_version = u_byte_to_int(header.get()?);
        if actual_version != version.version {
            return Err(exception(
                "picard.PicardException",
                format!(
                    "TileMetricsOutReader expects the version number to be {}.  Actual Version in Header({actual_version})",
                    version.version
                ),
            ));
        }
        let actual_size = u_byte_to_int(header.get()?);
        if actual_size != version.record_size {
            return Err(exception(
                "picard.PicardException",
                format!(
                    "TileMetricsOutReader expects the record size to be {}.  Actual Record Size in Header({actual_size})",
                    version.record_size
                ),
            ));
        }
        let density = if version == TileMetricsVersion::THREE {
            u_int_to_float(header.get_int()?)
        } else {
            0.0
        };
        Ok(Self {
            bb_iterator,
            density,
            version,
        })
    }

    pub fn hasNext(&self) -> bool {
        self.bb_iterator.has_next()
    }

    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> JResult<IlluminaTileMetrics> {
        // The mapped iterator reports NoSuchElementException on exhaustion.
        let block = self.bb_iterator.next()?;
        IlluminaTileMetrics::from_buffer(Some(&mut block.borrow_mut()), Some(self.version))
    }

    pub fn remove(&self) -> JResult<()> {
        self.bb_iterator.remove()
    }
    pub fn getDensity(&self) -> f32 {
        self.density
    }
    pub fn getVersion(&self) -> i32 {
        self.version.version
    }
}

#[derive(Debug)]
pub struct IlluminaTileMetrics {
    lane_tile_code: IlluminaLaneTileCode,
    metric_value: f32,
    record_type: i8,
}

#[allow(non_snake_case)]
impl IlluminaTileMetrics {
    pub fn from_buffer(
        bb: Option<&mut ByteBuffer>,
        version: Option<TileMetricsVersion>,
    ) -> JResult<Self> {
        let bb = bb.ok_or_else(|| {
            exception(
                "java.lang.NullPointerException",
                r#"Cannot invoke "java.nio.ByteBuffer.getShort()" because "bb" is null"#,
            )
        })?;
        let lane = u_short_to_int(bb.get_short()?);
        if version == Some(TileMetricsVersion::THREE) {
            // Consume only the first eleven bytes in the fifteen-byte record.
            let lane_tile_code = IlluminaLaneTileCode::new(lane, bb.get_int()?, 0);
            let record_type = bb.get()?;
            let metric_value = bb.get_float()?;
            Ok(Self {
                lane_tile_code,
                metric_value,
                record_type,
            })
        } else {
            // A null version argument follows the same branch as TWO.
            let tile = u_short_to_int(bb.get_short()?);
            let code = u_short_to_int(bb.get_short()?);
            Ok(Self::new(lane, tile, code, bb.get_float()?))
        }
    }
    pub fn new(lane_number: i32, tile_number: i32, metric_code: i32, metric_value: f32) -> Self {
        Self {
            lane_tile_code: IlluminaLaneTileCode::new(lane_number, tile_number, metric_code),
            metric_value,
            record_type: 0,
        }
    }
    pub fn getLaneNumber(&self) -> i32 {
        self.lane_tile_code.getLaneNumber()
    }
    pub fn getTileNumber(&self) -> i32 {
        self.lane_tile_code.getTileNumber()
    }
    pub fn getMetricCode(&self) -> i32 {
        self.lane_tile_code.getMetricCode()
    }
    pub fn getMetricValue(&self) -> f32 {
        self.metric_value
    }
    pub fn getLaneTileCode(&self) -> &IlluminaLaneTileCode {
        &self.lane_tile_code
    }
    pub fn equals(&self, other: Option<&dyn Any>) -> bool {
        // The Java source compares references to the codes. Each constructor
        // allocates its own code, even for identical field values.
        other
            .and_then(|v| v.downcast_ref::<Self>())
            .is_some_and(|that| {
                std::ptr::eq(&self.lane_tile_code, &that.lane_tile_code)
                    && self.metric_value == that.metric_value
            })
    }
    pub fn hashCode(&self) -> i32 {
        let text = format!(
            "{}:{}:{}:{}",
            self.getLaneNumber(),
            self.getTileNumber(),
            self.getMetricCode(),
            floatToString(self.metric_value)
        );
        JStr::from(text).hashCode()
    }
    pub fn isClusterRecord(&self) -> bool {
        self.record_type == b't' as i8
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct IlluminaLaneTileCode {
    lane_number: i32,
    tile_number: i32,
    metric_code: i32,
}

#[allow(non_snake_case)]
impl IlluminaLaneTileCode {
    pub fn new(lane_number: i32, tile_number: i32, metric_code: i32) -> Self {
        Self {
            lane_number,
            tile_number,
            metric_code,
        }
    }
    pub fn getLaneNumber(&self) -> i32 {
        self.lane_number
    }
    pub fn getTileNumber(&self) -> i32 {
        self.tile_number
    }
    pub fn getMetricCode(&self) -> i32 {
        self.metric_code
    }
    pub fn equals(&self, other: Option<&dyn Any>) -> bool {
        other.and_then(|v| v.downcast_ref::<Self>()) == Some(self)
    }
    pub fn hashCode(&self) -> i32 {
        self.lane_number
            .wrapping_mul(31)
            .wrapping_add(self.tile_number)
            .wrapping_mul(31)
            .wrapping_add(self.metric_code)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TileMetricsVersion {
    pub version: i32,
    header_size: i32,
    record_size: i32,
}

#[allow(non_snake_case)]
impl TileMetricsVersion {
    pub const TWO: Self = Self::new(2, 2, 10);
    pub const THREE: Self = Self::new(3, 6, 15);
    const fn new(version: i32, header_size: i32, record_size: i32) -> Self {
        Self {
            version,
            header_size,
            record_size,
        }
    }
    pub fn findByKey(id: i32) -> Option<Self> {
        [Self::TWO, Self::THREE]
            .into_iter()
            .find(|v| v.version == id)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::picard::illumina::parser::fakers::file_faker::allocate;

    #[test]
    fn identity_and_value_equality_differ() {
        let a = IlluminaTileMetrics::new(1, 2, 3, 0.25);
        let b = IlluminaTileMetrics::new(1, 2, 3, 0.25);
        assert!(a.equals(Some(&a)));
        assert!(!a.equals(Some(&b)));
        assert_eq!(a.hashCode(), b.hashCode());
        assert!(a.getLaneTileCode().equals(Some(b.getLaneTileCode())));
        let nan = IlluminaTileMetrics::new(1, 2, 3, f32::NAN);
        assert!(!nan.equals(Some(&nan)));
        assert!(!a.equals(None));
    }
    #[test]
    fn cluster_record_leaves_four_trailing_bytes() {
        let mut b = allocate(15).unwrap();
        b.put_short(-1).unwrap();
        b.put_int(-7).unwrap();
        b.put(b't' as i8).unwrap();
        b.put_float(0.125).unwrap();
        b.rewind();
        let record =
            IlluminaTileMetrics::from_buffer(Some(&mut b), Some(TileMetricsVersion::THREE))
                .unwrap();
        assert_eq!(record.getLaneNumber(), 65535);
        assert_eq!(record.getTileNumber(), -7);
        assert!(record.isClusterRecord());
        assert_eq!(b.position(), 11);
        assert_eq!(b.remaining(), 4);
    }
    #[test]
    fn null_version_and_truncated_value() {
        let mut b = allocate(9).unwrap();
        let error = IlluminaTileMetrics::from_buffer(Some(&mut b), None).unwrap_err();
        assert_eq!(error.class, "java.nio.BufferUnderflowException");
        assert_eq!(b.position(), 6);
        assert_eq!(TileMetricsVersion::findByKey(255), None);
    }
}
