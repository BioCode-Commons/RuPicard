//! Port of `picard/illumina/parser/readers/BaseBclReader.java` (owner: T33A).
#![allow(non_snake_case)]

use super::{
    super::{
        bcl_data::BclData, illumina_data::SharedRows, read_data::SharedBytes,
        read_structure::SharedInts,
    },
    bcl_quality_evaluation_strategy::BclQualityEvaluationStrategy,
    m_map_backed_iterator_factory::{absolute_path, file_path},
};
use ruhtsjdk::htsjdk::samtools::{
    Defaults, SAMFormatException,
    util::{BlockCompressedInputStream, IOUtil, RuntimeIOException},
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use rupicard_zlib::gzip_input::GzipReader;
use std::{
    fs::File,
    io::{self, BufRead, BufReader, Read, Seek, SeekFrom},
    path::{Path, PathBuf},
    rc::Rc,
    sync::Arc,
};

const MIN_QUALITY: u8 = BclQualityEvaluationStrategy::ILLUMINA_ALLEGED_MINIMUM_QUALITY as u8;
const BASE_MASK: usize = 3;
const BASE_LOOKUP: &[u8; 4] = b"ACGT";
const BCL_BASE_LOOKUP: [u8; 256] = {
    let mut table = [BaseBclReader::NO_CALL_BASE; 256];
    let mut i = 1;
    while i < table.len() {
        table[i] = BASE_LOOKUP[i & BASE_MASK];
        i += 1;
    }
    table
};
const BCL_QUAL_LOOKUP: [i8; 256] = {
    let mut table = [MIN_QUALITY as i8; 256];
    let mut i = 1;
    while i < table.len() {
        table[i] = (i >> 2) as i8;
        i += 1;
    }
    table
};

fn exception(class: &'static str, message: impl Into<String>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into().into()),
    }
}

fn null(message: &'static str) -> JavaException {
    exception("java.lang.NullPointerException", message)
}

fn bounds(index: i32, len: usize) -> JavaException {
    exception(
        "java.lang.ArrayIndexOutOfBoundsException",
        format!("Index {index} out of bounds for length {len}"),
    )
}

fn array<T: Default>(length: i32) -> JResult<Vec<T>> {
    let n = usize::try_from(length)
        .map_err(|_| exception("java.lang.NegativeArraySizeException", length.to_string()))?;
    if length >= i32::MAX - 1 {
        return Err(exception(
            "java.lang.OutOfMemoryError",
            "Requested array size exceeds VM limit",
        ));
    }
    let mut values = Vec::new();
    values
        .try_reserve_exact(n)
        .map_err(|_| exception("java.lang.OutOfMemoryError", "Java heap space"))?;
    values.resize_with(n, T::default);
    Ok(values)
}

pub struct BaseBclReader {
    pub streams: Vec<Option<BclInput>>,
    pub streamFiles: Vec<Option<PathBuf>>,
    pub outputLengths: SharedInts,
    pub numReads: i32,
    bclQualityEvaluationStrategy: Option<Arc<BclQualityEvaluationStrategy>>,
    pub numClustersPerCycle: Vec<i32>,
    pub cycles: i32,
}

impl BaseBclReader {
    pub const NO_CALL_BASE: u8 = b'N';

    pub fn new(
        outputLengths: Option<SharedInts>,
        bclQualityEvaluationStrategy: Option<Arc<BclQualityEvaluationStrategy>>,
    ) -> JResult<Self> {
        let outputLengths = outputLengths.ok_or_else(|| {
            null(r#"Cannot read the array length because "outputLengths" is null"#)
        })?;
        let numReads = outputLengths.borrow().len() as i32;
        let cycles = outputLengths
            .borrow()
            .iter()
            .copied()
            .fold(0i32, i32::wrapping_add);
        Ok(Self {
            outputLengths,
            numReads,
            bclQualityEvaluationStrategy,
            cycles,
            streams: array(cycles)?,
            streamFiles: array(cycles)?,
            numClustersPerCycle: array(cycles)?,
        })
    }

    pub fn withoutStrategy(outputLengths: Option<SharedInts>) -> JResult<Self> {
        Self::new(outputLengths, None)
    }

    pub fn getNumClusters(&self) -> JResult<i32> {
        self.numClustersPerCycle
            .first()
            .copied()
            .ok_or_else(|| bounds(0, 0))
    }

    pub fn open(
        &self,
        file: Option<&Path>,
        seekable: bool,
        isGzip: bool,
        isBgzf: bool,
    ) -> JResult<BclInput> {
        let file = file_path(file.ok_or_else(|| {
            null(r#"Cannot invoke "java.io.File.getAbsolutePath()" because "file" is null"#)
        })?);
        let path = if file.as_os_str().is_empty() {
            std::env::current_dir().unwrap_or_default()
        } else {
            absolute_path(&file)
        };
        if !isBgzf && seekable {
            let kind = if isGzip { "gzip" } else { "provided" };
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!(
                    "Cannot create a seekable reader for {kind} bcl: {}.",
                    path.display()
                ),
            ));
        }
        // FileInputStream and RandomAccessFile both reject directories on open.
        // IOUtil wraps the RandomAccessFile failure before it reaches Picard.
        let missing = |why: &str| {
            if isBgzf {
                exception(
                    "htsjdk.samtools.util.RuntimeIOException",
                    format!("java.io.FileNotFoundException: {} ({why})", file.display()),
                )
            } else {
                exception(
                    "picard.PicardException",
                    format!("File not found: ({})", path.display()),
                )
            }
        };
        let on_error = |cause: Option<&io::Error>| {
            if let Some(err) = cause.filter(|e| e.raw_os_error().is_some()) {
                missing(&io_detail(err))
            } else {
                exception(
                    "picard.PicardException",
                    format!("Error reading file: ({})", path.display()),
                )
            }
        };
        if file.is_dir() {
            return Err(missing("Is a directory"));
        }
        let kind = if isBgzf {
            let input =
                IOUtil::maybeBufferedSeekableFile(&file).map_err(|e| on_error(e.getCause()))?;
            Stream::Bgzf(Box::new(BlockCompressedInputStream::fromSeekable(input)))
        } else if isGzip {
            let source = File::open(&file).map_err(|e| on_error(Some(&e)))?;
            let input = GzipReader::new(source, Defaults::BUFFER_SIZE as usize / 2)
                .map_err(|_| on_error(None))?;
            Stream::Gzip(GzipInput::new(input))
        } else {
            let input = File::open(&file).map_err(|e| on_error(Some(&e)))?;
            Stream::Plain(BufReader::with_capacity(
                Defaults::BUFFER_SIZE as usize,
                input,
            ))
        };
        Ok(BclInput(Box::new(kind)))
    }

    // In a Java array assignment the outer subscript is evaluated before
    // the RHS. The final byte array's null/bounds checks come after the RHS.
    #[inline]
    fn store(
        rows: &SharedRows,
        read: i32,
        cycle: i32,
        value: impl FnOnce() -> JResult<u8>,
        diagnostic: &'static str,
    ) -> JResult<()> {
        // Use the in-place array during initial loading. Cloning its handle
        // for every cycle would publish an entire version per byte written.
        // A caller can hold a read borrow of the outer row table: in that
        // case an edit through a temporary handle must remain observable.
        let mut table;
        let mut shared;
        let row = if let Ok(rows) = rows.try_borrow_mut() {
            table = rows;
            let len = table.len();
            table
                .get_mut(read as usize)
                .ok_or_else(|| bounds(read, len))?
        } else {
            let table = rows.borrow();
            shared = table
                .get(read as usize)
                .ok_or_else(|| bounds(read, table.len()))?
                .clone();
            &mut shared
        };
        let value = value()?;
        let mut bytes = row.as_mut().ok_or_else(|| null(diagnostic))?.borrow_mut();
        let len = bytes.len();
        *bytes
            .get_mut(cycle as usize)
            .ok_or_else(|| bounds(cycle, len))? = value;
        Ok(())
    }

    #[inline]
    fn write_base(
        bclData: Option<&BclData>,
        read: i32,
        cycle: i32,
        byteToDecode: i32,
    ) -> JResult<&BclData> {
        let data = bclData
            .ok_or_else(|| null(r#"Cannot read field "bases" because "bclData" is null"#))?;
        Self::store(
            &data.bases,
            read,
            cycle,
            || {
                BCL_BASE_LOOKUP
                    .get(byteToDecode as usize)
                    .copied()
                    .ok_or_else(|| bounds(byteToDecode, 256))
            },
            r#"Cannot store to byte/boolean array because "bclData.bases[read]" is null"#,
        )?;
        Ok(data)
    }

    #[inline]
    pub fn decodeBasecall(
        &self,
        bclData: Option<&BclData>,
        read: i32,
        cycle: i32,
        byteToDecode: i32,
    ) -> JResult<()> {
        let data = Self::write_base(bclData, read, cycle, byteToDecode)?;
        Self::store(
            &data.qualities,
            read,
            cycle,
            || {
                let strategy=self.bclQualityEvaluationStrategy.as_ref().ok_or_else(||null(concat!(
            r#"Cannot invoke "picard.illumina.parser.readers.BclQualityEvaluationStrategy."#,
            r#"reviseAndConditionallyLogQuality(byte)" because "this.bclQualityEvaluationStrategy" is null"#
        )))?;
                let quality = strategy
                    .reviseAndConditionallyLogQuality(BCL_QUAL_LOOKUP[byteToDecode as usize]);
                Ok(quality as u8)
            },
            r#"Cannot store to byte/boolean array because "bclData.qualities[read]" is null"#,
        )
    }

    #[inline]
    pub fn decodeQualityBinnedBasecall(
        &self,
        bclData: Option<&BclData>,
        read: i32,
        cycle: i32,
        byteToDecode: i32,
        cycleData: Option<&CycleData>,
    ) -> JResult<()> {
        let data = Self::write_base(bclData, read, cycle, byteToDecode)?;
        Self::store(
            &data.qualities,
            read,
            cycle,
            || {
                let quality = if byteToDecode == 0 {
                    MIN_QUALITY
                } else {
                    let cycleData = cycleData.ok_or_else(|| {
                        null(r#"Cannot read field "qualityBins" because "cycleData" is null"#)
                    })?;
                    let bins=cycleData.qualityBins.as_ref().ok_or_else(||null(
                r#"Cannot load from byte/boolean array because "cycleData.qualityBins" is null"#))?.borrow();
                    let index = byteToDecode >> 2;
                    *bins
                        .get(index as usize)
                        .ok_or_else(|| bounds(index, bins.len()))?
                };
                Ok(quality)
            },
            r#"Cannot store to byte/boolean array because "bclData.qualities[read]" is null"#,
        )
    }
}

#[derive(Debug, Clone)]
pub struct CycleData {
    pub version: i16,
    pub headerSize: i32,
    pub bitsPerBasecall: i8,
    pub bitsPerQualityScore: i8,
    pub numberOfBins: i32,
    pub qualityBins: Option<SharedBytes>,
    pub numTiles: i32,
    pub tileInfo: Option<Rc<TileData>>,
    pub pfExcluded: bool,
}

impl CycleData {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        version: i16,
        headerSize: i32,
        bitsPerBasecall: i8,
        bitsPerQualityScore: i8,
        numberOfBins: i32,
        qualityBins: Option<SharedBytes>,
        numTiles: i32,
        tileInfo: Option<Rc<TileData>>,
        pfExcluded: bool,
    ) -> Self {
        Self {
            version,
            headerSize,
            bitsPerBasecall,
            bitsPerQualityScore,
            numberOfBins,
            qualityBins,
            numTiles,
            tileInfo,
            pfExcluded,
        }
    }

    pub fn getTileInfo(&self) -> Option<Rc<TileData>> {
        self.tileInfo.clone()
    }
}

#[derive(Debug, Clone)]
pub struct TileData {
    pub tileNum: i32,
    pub numClustersInTile: i32,
    pub uncompressedBlockSize: i32,
    pub compressedBlockSize: i32,
    pub filePosition: i64,
}

impl TileData {
    pub fn new(
        tileNum: i32,
        numClustersInTile: i32,
        uncompressedBlockSize: i32,
        compressedBlockSize: i32,
        filePosition: i64,
    ) -> Self {
        Self {
            tileNum,
            numClustersInTile,
            uncompressedBlockSize,
            compressedBlockSize,
            filePosition,
        }
    }

    pub fn getTileNum(&self) -> i32 {
        self.tileNum
    }
    pub fn getCompressedBlockSize(&self) -> i32 {
        self.compressedBlockSize
    }
    pub fn getNumClustersInTile(&self) -> i32 {
        self.numClustersInTile
    }
}

// Stream methods retain the Java byte counts and -1 at EOF. Buffered reads
// matter for CBCL's header/block boundary and for BclReader's first cycle.
pub struct BclInput(Box<Stream>);

enum Stream {
    Plain(BufReader<File>),
    Gzip(GzipInput),
    Bgzf(Box<BlockCompressedInputStream<'static>>),
    Closed,
}

// Native FileInputStream and RandomAccessFile errors expose strerror, without
// the numeric suffix added by std::io::Error's Display implementation.
fn io_detail(error: &io::Error) -> String {
    let mut detail = error.to_string();
    if let Some(code) = error.raw_os_error()
        && let Some(prefix) = detail.strip_suffix(&format!(" (os error {code})"))
    {
        detail.truncate(prefix.len());
    }
    detail
}

fn io_exception(error: io::Error) -> JavaException {
    let detail = io_detail(&error);
    if detail.starts_with(BlockCompressedInputStream::PREMATURE_END_MSG) {
        return exception("htsjdk.samtools.FileTruncatedException", detail);
    }
    if let Some(inner) = error.get_ref() {
        if let Some(sam) = inner.downcast_ref::<SAMFormatException>() {
            return JavaException {
                class: "htsjdk.samtools.SAMFormatException",
                message: sam.getMessage().map(Into::into),
            };
        }
        if let Some(runtime) = inner.downcast_ref::<RuntimeIOException>() {
            return JavaException {
                class: "htsjdk.samtools.util.RuntimeIOException",
                message: runtime.getMessage().map(Into::into),
            };
        }
    }
    exception("java.io.IOException", detail)
}

fn closed() -> JavaException {
    exception("java.io.IOException", "Stream closed")
}

struct GzipInput {
    stream: BufReader<GzipReader<File>>,
}
impl GzipInput {
    fn new(input: GzipReader<File>) -> Self {
        Self {
            stream: BufReader::with_capacity(Defaults::BUFFER_SIZE as usize / 2, input),
        }
    }
    fn available(&self) -> i32 {
        self.stream.buffer().len() as i32 + i32::from(self.stream.get_ref().available())
    }
    fn failure(error: io::Error) -> JavaException {
        match error.kind() {
            io::ErrorKind::InvalidData => {
                exception("java.util.zip.ZipException", error.to_string())
            }
            io::ErrorKind::UnexpectedEof => JavaException {
                class: "java.io.EOFException",
                message: error.get_ref().map(|e| e.to_string().into()),
            },
            _ => io_exception(error),
        }
    }
    fn read(&mut self, dst: &mut [u8]) -> JResult<usize> {
        let mut done = 0;
        while done < dst.len() {
            let n = self.stream.read(&mut dst[done..]).map_err(Self::failure)?;
            done += n;
            if n == 0 || self.available() == 0 {
                break;
            }
        }
        Ok(done)
    }
    fn skip(&mut self, count: i64) -> JResult<i64> {
        let n = (count as usize).min(self.stream.buffer().len());
        if n != 0 {
            self.stream.consume(n);
            return Ok(n as i64);
        }
        let limit = i64::from(i32::MAX).min(count);
        let mut discarded = [0; 512];
        let mut done = 0;
        while done < limit {
            let want = ((limit - done) as usize).min(discarded.len());
            let n = self
                .stream
                .get_mut()
                .read(&mut discarded[..want])
                .map_err(Self::failure)?;
            if n == 0 {
                break;
            }
            done += n as i64;
        }
        Ok(done)
    }
}
impl BclInput {
    pub fn is_bgzf(&self) -> bool {
        matches!(&*self.0, Stream::Bgzf(_))
    }

    pub fn read(&mut self, dst: &mut [u8]) -> JResult<i32> {
        let n = match &mut *self.0 {
            Stream::Closed => return Err(closed()),
            _ if dst.is_empty() => return Ok(0),
            Stream::Bgzf(input) => return input.readBuffer(dst).map_err(io_exception),
            Stream::Gzip(input) => input.read(dst)?,
            Stream::Plain(input) => {
                let mut done = 0;
                while done < dst.len() {
                    let n = input.read(&mut dst[done..]).map_err(io_exception)?;
                    if n == 0 {
                        break;
                    }
                    done += n;
                }
                done
            }
        };
        Ok(if n == 0 { -1 } else { n as i32 })
    }

    pub fn read_byte(&mut self) -> JResult<i32> {
        let mut byte = [0];
        Ok(if self.read(&mut byte)? < 0 {
            -1
        } else {
            i32::from(byte[0])
        })
    }

    pub fn available(&mut self) -> JResult<i32> {
        match &mut *self.0 {
            Stream::Plain(input) => {
                let pos = input.stream_position().map_err(io_exception)?;
                let len = input.get_ref().metadata().map_err(io_exception)?.len();
                Ok(len.saturating_sub(pos).min(i32::MAX as u64) as i32)
            }
            Stream::Gzip(input) => Ok(input.available()),
            Stream::Bgzf(input) => input.available().map_err(io_exception),
            Stream::Closed => Err(closed()),
        }
    }

    pub fn skip(&mut self, count: i64) -> JResult<i64> {
        if matches!(&*self.0, Stream::Closed) {
            return Err(closed());
        }
        if count <= 0 {
            return Ok(0);
        }
        // BufferedInputStream skips only the resident bytes if any remain,
        // even if the request would extend past the buffer.
        let limit = match &mut *self.0 {
            Stream::Plain(input) => {
                let n = (count as usize).min(input.buffer().len());
                if n != 0 {
                    input.consume(n);
                    return Ok(n as i64);
                }
                input.seek(SeekFrom::Current(count)).map_err(io_exception)?;
                return Ok(count);
            }
            Stream::Gzip(input) => return input.skip(count),
            Stream::Bgzf(_) => count,
            Stream::Closed => return Err(closed()),
        };
        let mut discarded = [0; 2048];
        let mut done = 0;
        while done < limit {
            let want = ((limit - done) as usize).min(discarded.len());
            let n = self.read(&mut discarded[..want])?;
            if n < 0 {
                break;
            }
            done += i64::from(n);
        }
        Ok(done)
    }

    pub fn seek(&mut self, position: i64) -> JResult<()> {
        match &mut *self.0 {
            Stream::Bgzf(input) => input.seek(position).map_err(io_exception),
            _ => Err(exception(
                "java.io.IOException",
                BlockCompressedInputStream::CANNOT_SEEK_STREAM_MSG,
            )),
        }
    }

    /// Check is_bgzf before using the HTSJDK virtual file pointer.
    pub fn getFilePointer(&self) -> i64 {
        match &*self.0 {
            Stream::Bgzf(input) => input.getFilePointer(),
            _ => -1,
        }
    }

    pub fn close(&mut self) -> JResult<()> {
        match &mut *self.0 {
            Stream::Bgzf(input) => input.close().map_err(io_exception),
            _ => {
                *self.0 = Stream::Closed;
                Ok(())
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::cell::RefCell;

    fn lengths(v: &[i32]) -> SharedInts {
        Rc::new(RefCell::new(v.to_vec()))
    }

    #[test]
    fn decode_updates_saved_handles_with_or_without_a_borrowed_table() {
        let reader = BaseBclReader::new(
            Some(lengths(&[2])),
            Some(Arc::new(BclQualityEvaluationStrategy::new(2))),
        )
        .unwrap();
        let data = BclData::new(Some(&[2])).unwrap();
        let bases = data.bases.borrow()[0].as_ref().unwrap().clone();
        let qualities = data.qualities.borrow()[0].as_ref().unwrap().clone();
        reader.decodeBasecall(Some(&data), 0, 0, 40).unwrap();
        let rows = data.bases.borrow();
        let scores = data.qualities.borrow();
        reader.decodeBasecall(Some(&data), 0, 1, 45).unwrap();
        assert_eq!(bases.borrow(), b"AC");
        assert_eq!(qualities.borrow(), &[10, 11]);
        assert_eq!(rows[0].as_ref().unwrap().borrow(), bases.borrow());
        assert_eq!(scores[0].as_ref().unwrap().borrow(), qualities.borrow());
    }

    #[test]
    fn borrowed_lengths_and_initial_cycle_arrays() {
        let lens = lengths(&[3, -1, 2]);
        let mut reader = BaseBclReader::withoutStrategy(Some(lens.clone())).unwrap();
        lens.borrow_mut()[1] = 10;
        assert_eq!(reader.outputLengths.borrow()[1], 10);
        assert_eq!((reader.numReads, reader.cycles), (3, 4));
        assert_eq!(reader.streams.len(), 4);
        assert!(reader.streams.iter().all(Option::is_none));
        assert_eq!(reader.streamFiles, vec![None; 4]);
        assert_eq!(reader.numClustersPerCycle, vec![0; 4]);
        reader.numClustersPerCycle[0] = -17;
        assert_eq!(reader.getNumClusters().unwrap(), -17);
        let empty = BaseBclReader::withoutStrategy(Some(lengths(&[1, -1]))).unwrap();
        assert_eq!(empty.getNumClusters().unwrap_err(), bounds(0, 0));
        let result = BaseBclReader::withoutStrategy(Some(lengths(&[i32::MAX, 1])));
        assert_eq!(
            result.err().unwrap(),
            exception("java.lang.NegativeArraySizeException", "-2147483648")
        );
    }

    #[test]
    fn decode_all_bytes_into_distinct_offsets() {
        let strategy = Arc::new(BclQualityEvaluationStrategy::new(2));
        let lengths = [1, 256];
        let reader =
            BaseBclReader::new(Some(self::lengths(&lengths)), Some(strategy.clone())).unwrap();
        let data = BclData::new(Some(&lengths)).unwrap();
        for code in 0..=255 {
            reader
                .decodeBasecall(Some(&data), 1, 255 - code, code)
                .unwrap();
        }
        let bases = data.bases.borrow();
        let qualities = data.qualities.borrow();
        assert_eq!(bases[0].as_ref().unwrap().borrow(), &[0]);
        let bases = bases[1].as_ref().unwrap().borrow();
        let qualities = qualities[1].as_ref().unwrap().borrow();
        for code in 0..256 {
            let base = if code == 0 { b'N' } else { b"ACGT"[code % 4] };
            let quality = if code == 0 {
                2
            } else {
                (code / 4).max(1) as u8
            };
            assert_eq!((bases[255 - code], qualities[255 - code]), (base, quality));
        }
        let frequencies = strategy.getPoorQualityFrequencies();
        assert_eq!(frequencies.get(0), Some(3));
        assert_eq!(frequencies.get(1), Some(4));
        assert_eq!(frequencies.len(), 2);
    }

    #[test]
    fn java_store_checks_follow_the_rhs_even_when_writes_fail() {
        let strategy = Arc::new(BclQualityEvaluationStrategy::new(2));
        let reader = BaseBclReader::new(Some(lengths(&[1])), Some(strategy.clone())).unwrap();
        let data = BclData::new(Some(&[1])).unwrap();
        data.qualities.borrow_mut()[0] = None;
        let error = reader.decodeBasecall(Some(&data), 0, 0, 1).unwrap_err();
        assert_eq!(error.class, "java.lang.NullPointerException");
        assert_eq!(data.bases.borrow()[0].as_ref().unwrap().borrow()[0], b'C');
        assert_eq!(strategy.getPoorQualityFrequencies().get(0), Some(1));
        data.bases.borrow_mut()[0] = None;
        assert_eq!(
            reader.decodeBasecall(Some(&data), 0, 8, 256).unwrap_err(),
            bounds(256, 256)
        );
        assert_eq!(
            reader.decodeBasecall(Some(&data), 3, 8, -1).unwrap_err(),
            bounds(3, 1)
        );
        assert_eq!(strategy.getPoorQualityFrequencies().get(0), Some(1));
    }

    #[test]
    fn binned_no_call_and_live_quality_bins_keep_unsigned_bytes() {
        let tile = Rc::new(TileData::new(1101, -3, 21, 17, 1i64 << 44));
        let mut bins = crate::picard::illumina::parser::read_data::SharedBytes::new(vec![0; 64]);
        let metadata = CycleData::new(
            -1,
            -2,
            2,
            2,
            1,
            Some(bins.clone()),
            1,
            Some(tile.clone()),
            true,
        );
        assert!(Rc::ptr_eq(&metadata.getTileInfo().unwrap(), &tile));
        assert_eq!(
            (
                tile.getTileNum(),
                tile.getNumClustersInTile(),
                tile.getCompressedBlockSize(),
                tile.filePosition
            ),
            (1101, -3, 17, 1i64 << 44)
        );
        let reader = BaseBclReader::withoutStrategy(Some(lengths(&[2]))).unwrap();
        let data = BclData::new(Some(&[2])).unwrap();
        reader
            .decodeQualityBinnedBasecall(Some(&data), 0, 0, 0, None)
            .unwrap();
        bins.borrow_mut()[63] = 255;
        reader
            .decodeQualityBinnedBasecall(Some(&data), 0, 1, 255, Some(&metadata))
            .unwrap();
        assert_eq!(data.bases.borrow()[0].as_ref().unwrap().borrow(), b"NT");
        assert_eq!(
            data.qualities.borrow()[0].as_ref().unwrap().borrow(),
            &[2, 255]
        );
        // A Java byte array has a fixed length. Supply separate cycle
        // metadata with three bins to exercise the same bounds error.
        let short = crate::picard::illumina::parser::read_data::SharedBytes::new(
            bins.borrow()[..3].to_vec(),
        );
        let metadata = CycleData::new(-1, -2, 2, 2, 1, Some(short), 1, Some(tile.clone()), true);
        assert_eq!(
            reader
                .decodeQualityBinnedBasecall(Some(&data), 0, 1, 248, Some(&metadata))
                .unwrap_err(),
            bounds(62, 3)
        );
        assert_eq!(data.bases.borrow()[0].as_ref().unwrap().borrow()[1], b'A');
        assert_eq!(
            data.qualities.borrow()[0].as_ref().unwrap().borrow()[1],
            255
        );
    }

    #[test]
    fn open_dispatch_checks_seek_before_open_except_for_bgzf() {
        let reader = BaseBclReader::withoutStrategy(Some(lengths(&[1]))).unwrap();
        let file = Some(Path::new("."));
        for gzip in [false, true] {
            let e = reader.open(file, true, gzip, false).err().unwrap();
            assert_eq!(e.class, "java.lang.IllegalArgumentException");
            assert_eq!(
                reader.open(file, false, gzip, false).err().unwrap().class,
                "picard.PicardException"
            );
            let e = reader.open(file, true, gzip, true).err().unwrap();
            assert_eq!(e.class, "htsjdk.samtools.util.RuntimeIOException");
        }
    }
}
