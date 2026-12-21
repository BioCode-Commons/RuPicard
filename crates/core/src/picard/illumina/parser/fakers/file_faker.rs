//! Port of `picard/illumina/parser/fakers/FileFaker.java` (owner: T33A).

use super::super::{readers::m_map_backed_iterator_factory::ByteBuffer, tile_index::TileIndex};
use ruhtsjdk::htsjdk::samtools::util::BlockCompressedOutputStream;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use rupicard_zlib::gzip::GzipWriter;
use std::{
    fs::{File, create_dir_all},
    io::{self, Write},
    path::Path,
};

/// FileFaker reuses these two fields across calls, including failed calls.
#[derive(Default, Debug)]
pub struct FakerState {
    pub size: i32,
    pub tiles: Option<Vec<Option<i32>>>,
}

pub(super) fn null(message: &'static str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(message.into()),
    }
}

pub(super) fn expected_tiles() -> JavaException {
    null(r#"Cannot invoke "java.util.List.size()" because "expectedTiles" is null"#)
}

pub(super) fn tile_count(state: &FakerState) -> JResult<i32> {
    state.tiles.as_ref().map(|t| t.len() as i32).ok_or_else(|| {
        null(r#"Cannot invoke "java.util.List.size()" because "this.tiles" is null"#)
    })
}

pub(super) fn index_tiles(state: &mut FakerState, index: Option<&TileIndex>) -> JResult<()> {
    let index=index.ok_or_else(||null(r#"Cannot invoke "picard.illumina.parser.TileIndex.getTiles()" because "tileIndex" is null"#))?;
    state.tiles = Some(index.get_tiles().into_iter().map(Some).collect());
    Ok(())
}

pub fn allocate(size: i32) -> JResult<ByteBuffer> {
    if size < 0 {
        return Err(JavaException {
            class: "java.lang.IllegalArgumentException",
            message: Some(format!("capacity < 0: ({size} < 0)").into()),
        });
    }
    let mut array = Vec::new();
    array
        .try_reserve_exact(size as usize)
        .map_err(|_| JavaException {
            class: "java.lang.OutOfMemoryError",
            message: Some("Java heap space".into()),
        })?;
    array.resize(size as usize, 0);
    Ok(ByteBuffer::little_endian(array))
}

pub(super) fn int_buffer(buffer: Option<&mut ByteBuffer>) -> JResult<&mut ByteBuffer> {
    buffer.ok_or_else(|| {
        null(r#"Cannot invoke "java.nio.ByteBuffer.putInt(int)" because "buffer" is null"#)
    })
}

/// ByteBuffer.put(byte[]) checks the entire length before touching the array.
pub(super) fn put_bytes(buffer: Option<&mut ByteBuffer>, data: &[u8]) -> JResult<()> {
    let buffer = buffer.ok_or_else(|| {
        null(r#"Cannot invoke "java.nio.ByteBuffer.put(byte[])" because "buffer" is null"#)
    })?;
    if (buffer.remaining() as usize) < data.len() {
        return Err(JavaException {
            class: "java.nio.BufferOverflowException",
            message: None,
        });
    }
    let offset = buffer.position() as usize;
    let end = offset + data.len();
    buffer.array_mut()[offset..end].copy_from_slice(data);
    buffer.set_position(end as i32)
}

fn reason(e: &io::Error) -> String {
    let text = e.to_string();
    text.split(" (os error ")
        .next()
        .unwrap_or(&text)
        .to_string()
}

pub(super) fn io_fault(e: io::Error) -> JavaException {
    JavaException {
        class: "java.io.IOException",
        message: Some(reason(&e).into()),
    }
}

pub(super) fn create(path: Option<&Path>) -> JResult<File> {
    let path = path.ok_or(JavaException {
        class: "java.lang.NullPointerException",
        message: None,
    })?;
    File::create(path).map_err(|e| JavaException {
        class: "java.io.FileNotFoundException",
        message: Some(format!("{} ({})", path.display(), reason(&e)).into()),
    })
}

pub(super) fn write_index(mut file: File, buffer: &mut ByteBuffer) -> JResult<()> {
    buffer.flip();
    file.write_all(&buffer.array()[..buffer.limit() as usize])
        .map_err(io_fault)?;
    file.sync_all().map_err(io_fault)
}

// Streams are opened before the buffer size is evaluated. In particular,
// a failed allocation can leave an empty file or only the gzip header.
pub(super) enum Output {
    Raw(File),
    Gzip(Box<GzipWriter<File>>),
    Bgzf(Box<BlockCompressedOutputStream<'static>>),
}

impl Output {
    pub(super) fn open(path: Option<&Path>) -> JResult<Self> {
        let path = path.ok_or_else(|| {
            null(r#"Cannot invoke "java.io.File.getAbsolutePath()" because "file" is null"#)
        })?;
        let filename = path.as_os_str().as_encoded_bytes();
        if filename.ends_with(b".gz") {
            let stream = GzipWriter::new(create(Some(path))?, -1).map_err(io_fault)?;
            Ok(Self::Gzip(Box::new(stream)))
        } else if filename.ends_with(b".bgzf") {
            let stream = BlockCompressedOutputStream::create(path).map_err(|_| JavaException {
                class: "htsjdk.samtools.util.RuntimeIOException",
                message: Some(format!("Error opening: {}", path.display()).into()),
            })?;
            Ok(Self::Bgzf(Box::new(stream)))
        } else {
            Ok(Self::Raw(create(Some(path))?))
        }
    }
    pub(super) fn write(&mut self, data: &[u8]) -> JResult<()> {
        match self {
            Self::Raw(w) => w.write_all(data),
            Self::Gzip(w) => w.write_all(data),
            Self::Bgzf(w) => w.write_all(data),
        }
        .map_err(io_fault)
    }
    pub(super) fn close(mut self) -> JResult<()> {
        match &mut self {
            Self::Raw(w) => w.flush(),
            Self::Gzip(w) => w.finish(),
            Self::Bgzf(w) => w.close(),
        }
        .map_err(io_fault)
    }
}

#[allow(non_snake_case)]
pub trait FileFaker {
    fn state(&self) -> &FakerState;
    fn state_mut(&mut self) -> &mut FakerState;
    fn fakeFile(&mut self, buffer: Option<&mut ByteBuffer>) -> JResult<()>;
    fn addLeadingZeros(&self) -> bool;
    fn bufferSize(&self) -> JResult<i32>;

    fn fakeFileForTile(
        &mut self,
        base: Option<&Path>,
        tile: i32,
        lane: i32,
        extension: Option<&str>,
    ) -> JResult<()> {
        self.fakeFileForTiles(base, Some(vec![Some(tile)]), lane, extension)
    }

    fn fakeFileForTiles(
        &mut self,
        base: Option<&Path>,
        tiles: Option<Vec<Option<i32>>>,
        lane: i32,
        extension: Option<&str>,
    ) -> JResult<()> {
        let base = base.ok_or_else(|| {
            null(r#"Cannot invoke "java.io.File.exists()" because "base" is null"#)
        })?;
        // Java silently skips the entire operation if mkdirs() returns false.
        if !base.exists() && (base.as_os_str().is_empty() || create_dir_all(base).is_err()) {
            return Ok(());
        }
        self.state_mut().tiles = tiles;
        let tiles = self.state().tiles.as_deref().ok_or_else(expected_tiles)?;
        let suffix = extension.unwrap_or("null");
        let name = if let [tile] = tiles {
            let mut text = tile.map_or_else(|| "null".to_owned(), |v| v.to_string());
            if self.addLeadingZeros() {
                while text.len() < 4 {
                    text.insert(0, '0');
                }
            }
            format!("s_{lane}_{text}{suffix}")
        } else {
            format!("s_{lane}{suffix}")
        };
        let size = self.bufferSize()?;
        self.fakeCycleFile(Some(&base.join(name)), Some(size))
    }

    fn fakeCycleFile(&mut self, path: Option<&Path>, size: Option<i32>) -> JResult<()> {
        self.state_mut().size = size.unwrap_or(1);
        let mut output = Output::open(path)?;
        let mut buffer = allocate(self.bufferSize()?)?;
        self.fakeFile(Some(&mut buffer))?;
        buffer.flip();
        output.write(&buffer.array()[..buffer.limit() as usize])?;
        // Closing the channel also closes its stream. FileFaker closes
        // the stream again. HTSJDK 5.0.0 attempts another terminator on
        // the closed channel, throwing RuntimeIOException after the first
        // close has made the entire file readable. RuHTSJDK 8ff85f6 treats
        // close as idempotent. The dedicated multi-tile path closes once.
        let block_compressed = matches!(output, Output::Bgzf(_));
        output.close()?;
        if block_compressed {
            return Err(JavaException {
                class: "htsjdk.samtools.util.RuntimeIOException",
                message: None,
            });
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::super::{
        barcode_file_faker::BarcodeFileFaker, bcl_file_faker::BclFileFaker,
        bcl_index_faker::BclIndexFaker, filter_file_faker::FilterFileFaker,
    };
    use super::*;
    #[test]
    fn an_overflow_keeps_only_successful_writes() {
        let mut bcl = BclFileFaker::default();
        bcl.state_mut().size = 4;
        let mut buf = allocate(6).unwrap();
        assert_eq!(
            bcl.fakeFile(Some(&mut buf)).unwrap_err().class,
            "java.nio.BufferOverflowException"
        );
        assert_eq!(bcl.state().size, 2);
        assert_eq!(buf.position(), 6);
        assert_eq!(buf.array(), &[4, 0, 0, 0, 0, 0]);
        let mut text = BarcodeFileFaker::default();
        buf.set_position(1).unwrap();
        assert!(text.fakeFile(Some(&mut buf)).is_err());
        assert_eq!(buf.position(), 1);
    }
    #[test]
    fn generic_index_size_omits_header() {
        let mut index = BclIndexFaker::default();
        index.state_mut().tiles = Some(vec![Some(17), Some(29)]);
        let mut buf = allocate(index.bufferSize().unwrap()).unwrap();
        assert_eq!(
            index.fakeFile(Some(&mut buf)).unwrap_err().class,
            "java.nio.BufferOverflowException"
        );
        assert_eq!(buf.position(), 16);
        assert_eq!(buf.array()[4], 2);
        assert_eq!(buf.array()[8], 1);
    }
    #[test]
    fn sizes_are_java_bit_counts_but_channels_write_only_the_prefix() {
        let mut filter = FilterFileFaker::default();
        assert_eq!(filter.bufferSize(), Ok(96));
        let mut buf = allocate(96).unwrap();
        filter.fakeFile(Some(&mut buf)).unwrap();
        buf.flip();
        assert_eq!(buf.limit(), 13);
    }
}
