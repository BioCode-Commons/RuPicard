//! Port of `picard/illumina/parser/readers/BaseBclReader.java` (owner: T33A).
#![allow(non_snake_case)]

use super::{
    super::read_structure::SharedInts,
    bcl_quality_evaluation_strategy::BclQualityEvaluationStrategy,
};
use crate::helpers::paths::absolute_path;
use crate::helpers::{
    exceptions::{self, Outcome, bounds, error, null},
    uncaught::java_class,
};
use ruhtsjdk::htsjdk::samtools::{
    Defaults,
    util::{BlockCompressedInputStream, IOUtil, zip::ZlibInflate},
};
use rupicard_jdk::java::{
    io::streams::{self, Available, BufferedInput, FileInputStream, GzipInput, NoneAvailable},
    lang::throwable::{JResult, JavaException, ThrowableRef},
};
use std::{
    fs::File,
    io::{self, Read},
    path::{Path, PathBuf},
    sync::Arc,
};

const RUNTIME_IO: &str = "htsjdk.samtools.util.RuntimeIOException";
const MIN_QUALITY: u8 = BclQualityEvaluationStrategy::ILLUMINA_ALLEGED_MINIMUM_QUALITY as u8;

fn array<T: Default>(length: i32) -> JResult<Vec<T>> {
    let n = usize::try_from(length)
        .map_err(|_| error("java.lang.NegativeArraySizeException", length.to_string()))?;
    if length >= i32::MAX - 1 {
        return Err(error(
            "java.lang.OutOfMemoryError",
            "Requested array size exceeds VM limit",
        ));
    }
    let mut values = Vec::new();
    values
        .try_reserve_exact(n)
        .map_err(|_| error("java.lang.OutOfMemoryError", "Java heap space"))?;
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
        let numReads = outputLengths.len() as i32;
        let cycles = outputLengths.iter().copied().fold(0i32, i32::wrapping_add);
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
    ) -> Outcome<BclInput> {
        let file = IOUtil::filePath(file.ok_or_else(|| {
            null(r#"Cannot invoke "java.io.File.getAbsolutePath()" because "file" is null"#)
        })?);
        let path = absolute_path(&file);
        if !isBgzf && seekable {
            let kind = if isGzip { "gzip" } else { "provided" };
            return Err(exceptions::illegal_argument(format!(
                "Cannot create a seekable reader for {kind} bcl: {}.",
                path.display()
            ))
            .into());
        }
        // FileInputStream and RandomAccessFile both reject directories on open.
        // IOUtil wraps the RandomAccessFile failure before it reaches Picard.
        let missing = |why: &str| {
            let cause = format!("{} ({why})", file.display());
            let cause = error("java.io.FileNotFoundException", cause);
            let thrown = if isBgzf {
                exceptions::error(RUNTIME_IO, cause.to_string())
            } else {
                exceptions::picard_error(format!("File not found: ({})", path.display()))
            };
            exceptions::caused(thrown, cause)
        };
        let on_error = |cause: io::Error| {
            if cause.raw_os_error().is_some() {
                return missing(&exceptions::reason(&cause));
            }
            let message = format!("Error reading file: ({})", path.display());
            exceptions::caused(exceptions::picard_error(message), io_exception(cause))
        };
        if file.is_dir() {
            return Err(missing("Is a directory"));
        }
        let kind = if isBgzf {
            let input = IOUtil::maybeBufferedSeekableFile(&file).map_err(|e| {
                let why = e.getCause().map(exceptions::reason);
                missing(&why.unwrap_or_else(|| e.to_string()))
            })?;
            Stream::Bgzf(Box::new(BlockCompressedInputStream::fromSeekable(input)))
        } else if isGzip {
            let source = File::open(&file).map_err(on_error)?;
            let size = Defaults::BUFFER_SIZE as usize / 2;
            let input = GzipInput::new(source, size, ZlibInflate::new())
                .and_then(|gzip| BufferedInput::new(gzip, size))
                .map_err(on_error)?;
            Stream::Gzip(Box::new(input))
        } else {
            let source = File::open(&file).map_err(on_error)?;
            let input = BufferedInput::new(FileInputStream(source), Defaults::BUFFER_SIZE as usize)
                .map_err(on_error)?;
            Stream::Plain(input)
        };
        Ok(BclInput(Box::new(kind)))
    }

    /// The base and the revised quality of one call. The two low bits select
    /// the base, the others hold the quality, and zero is a no-call.
    // Written without a table so that whole rows are decoded with vector code.
    #[inline(always)]
    pub fn decodeBasecall(byteToDecode: u8) -> (u8, u8) {
        // "ACGT" from the bits: +2 for C, +6 for G and 11 more for T.
        let (low, high) = (byteToDecode & 1, byteToDecode >> 1 & 1);
        let base = b'A' + 2 * low + 6 * high + 11 * (low & high);
        let quality = (byteToDecode >> 2).max(1);
        if byteToDecode == 0 {
            (Self::NO_CALL_BASE, MIN_QUALITY)
        } else {
            (base, quality)
        }
    }

    /// Report the calls of one cycle whose quality is below Illumina's
    /// alleged minimum. `decodeBasecall` revises those qualities.
    pub fn logPoorQualities(&self, calls: &[u8]) -> JResult<()> {
        let strategy=self.bclQualityEvaluationStrategy.as_ref().ok_or_else(||null(concat!(
            r#"Cannot invoke "picard.illumina.parser.readers.BclQualityEvaluationStrategy."#,
            r#"reviseAndConditionallyLogQuality(byte)" because "this.bclQualityEvaluationStrategy" is null"#
        )))?;
        // Called bases with quality 0 are the bytes 1 to 3, with quality 1 the bytes 4 to 7.
        let count = |first: u8, n: u8| -> i32 {
            calls
                .iter()
                .map(|call| i32::from(call.wrapping_sub(first) < n))
                .sum()
        };
        for (quality, n) in [(0, count(1, 3)), (1, count(4, 4))] {
            if n != 0 {
                strategy.logQuality(quality, n);
            }
        }
        Ok(())
    }

    /// The base and the binned quality of one CBCL call.
    #[inline]
    pub fn decodeQualityBinnedBasecall(
        byteToDecode: u8,
        cycleData: &CycleData,
    ) -> JResult<(u8, u8)> {
        if byteToDecode == 0 {
            return Ok((Self::NO_CALL_BASE, MIN_QUALITY));
        }
        let bins = &cycleData.qualityBins;
        let index = byteToDecode >> 2;
        let quality = *bins
            .get(usize::from(index))
            .ok_or_else(|| bounds(i32::from(index), bins.len()))?;
        Ok((Self::decodeBasecall(byteToDecode).0, quality))
    }
}

#[derive(Debug, Clone)]
pub struct CycleData {
    pub version: i16,
    pub headerSize: i32,
    pub bitsPerBasecall: i8,
    pub bitsPerQualityScore: i8,
    pub numberOfBins: i32,
    pub qualityBins: Vec<u8>,
    pub numTiles: i32,
    pub tileInfo: Option<TileData>,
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
        qualityBins: Vec<u8>,
        numTiles: i32,
        tileInfo: Option<TileData>,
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

    pub fn getTileInfo(&self) -> Option<&TileData> {
        self.tileInfo.as_ref()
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
    Plain(BufferedInput<FileInputStream>),
    Gzip(Box<BufferedInput<GzipInput<File, ZlibInflate>>>),
    Bgzf(Box<BlockCompressedInputStream<'static>>),
    Closed,
}

/// `catch (IOException e) { throw new C(text, e); }`
pub(super) fn rethrown(
    e: impl Into<ThrowableRef>,
    class: &'static str,
    text: impl Into<String>,
) -> ThrowableRef {
    let e = e.into();
    if !exceptions::is_subclass(e.class(), "java.io.IOException") {
        return e;
    }
    exceptions::caused(exceptions::error(class, text.into()), e)
}

pub(in super::super) fn io_exception(e: io::Error) -> JavaException {
    if let Some(thrown) = streams::thrown(&e) {
        return thrown;
    }
    let detail = exceptions::reason(&e);
    if detail.starts_with(BlockCompressedInputStream::PREMATURE_END_MSG) {
        return error("htsjdk.samtools.FileTruncatedException", detail);
    }
    if let Some((class, message)) = java_class(&e) {
        let message = message.map(Into::into);
        return JavaException { class, message };
    }
    error("java.io.IOException", detail)
}

fn closed() -> JavaException {
    error("java.io.IOException", "Stream closed")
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
            Stream::Gzip(input) => input.read(dst).map_err(io_exception)?,
            Stream::Plain(input) => input.read(dst).map_err(io_exception)?,
        };
        Ok(if n == 0 { -1 } else { n as i32 })
    }

    pub fn available(&mut self) -> JResult<i32> {
        match &mut *self.0 {
            Stream::Plain(input) => Ok(input.available().map_err(io_exception)? as i32),
            Stream::Gzip(input) => Ok(input.available().map_err(io_exception)? as i32),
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
        let skipped = match &mut *self.0 {
            Stream::Plain(input) => input.skip(count as u64),
            Stream::Gzip(input) => input.skip(count as u64),
            // HTSJDK's class has the skip of InputStream.
            Stream::Bgzf(input) => NoneAvailable(&mut **input).skip(count as u64),
            Stream::Closed => return Err(closed()),
        };
        Ok(skipped.map_err(io_exception)? as i64)
    }

    pub fn seek(&mut self, position: i64) -> JResult<()> {
        match &mut *self.0 {
            Stream::Bgzf(input) => input.seek(position).map_err(io_exception),
            _ => Err(error(
                "java.io.IOException",
                BlockCompressedInputStream::CANNOT_SEEK_STREAM_MSG,
            )),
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

    fn lengths(v: &[i32]) -> SharedInts {
        v.into()
    }

    #[test]
    fn initial_cycle_arrays() {
        let mut reader = BaseBclReader::withoutStrategy(Some(lengths(&[3, 2]))).unwrap();
        assert_eq!((reader.numReads, reader.cycles), (2, 5));
        assert_eq!(reader.streams.len(), 5);
        assert!(reader.streams.iter().all(Option::is_none));
        assert_eq!(reader.streamFiles, vec![None; 5]);
        assert_eq!(reader.numClustersPerCycle, vec![0; 5]);
        reader.numClustersPerCycle[0] = -17;
        assert_eq!(reader.getNumClusters().unwrap(), -17);
        let empty = BaseBclReader::withoutStrategy(Some(lengths(&[]))).unwrap();
        assert_eq!(empty.getNumClusters().unwrap_err(), bounds(0, 0));
        let result = BaseBclReader::withoutStrategy(Some(lengths(&[i32::MAX, 1])));
        assert_eq!(
            result.err().unwrap(),
            error("java.lang.NegativeArraySizeException", "-2147483648")
        );
    }

    #[test]
    fn every_call_and_its_quality_count() {
        let strategy = Arc::new(BclQualityEvaluationStrategy::new(2));
        let reader = BaseBclReader::new(Some(lengths(&[1])), Some(strategy.clone())).unwrap();
        for call in 0..=255u8 {
            let base = if call == 0 {
                b'N'
            } else {
                b"ACGT"[usize::from(call % 4)]
            };
            let quality = if call == 0 { 2 } else { (call / 4).max(1) };
            assert_eq!(BaseBclReader::decodeBasecall(call), (base, quality));
            reader.logPoorQualities(&[call]).unwrap();
        }
        reader.logPoorQualities(&[0, 1, 4, 7, 8]).unwrap();
        let frequencies = strategy.getPoorQualityFrequencies();
        assert_eq!(frequencies.get(0), Some(4));
        assert_eq!(frequencies.get(1), Some(6));
        assert_eq!(frequencies.len(), 2);
    }

    #[test]
    fn binned_no_call_and_unsigned_bins() {
        let tile = TileData::new(1101, -3, 21, 17, 1i64 << 44);
        let mut bins = vec![0; 64];
        bins[63] = 255;
        let mut cycle = CycleData::new(-1, -2, 2, 2, 1, bins, 1, Some(tile), true);
        assert_eq!(cycle.getTileInfo().unwrap().getTileNum(), 1101);
        let decode = BaseBclReader::decodeQualityBinnedBasecall;
        assert_eq!(decode(0, &cycle).unwrap(), (b'N', 2));
        assert_eq!(decode(255, &cycle).unwrap(), (b'T', 255));
        cycle.qualityBins.truncate(3);
        assert_eq!(decode(248, &cycle).unwrap_err(), bounds(62, 3));
    }

    #[test]
    fn open_dispatch_checks_seek_before_open_except_for_bgzf() {
        let reader = BaseBclReader::withoutStrategy(Some(lengths(&[1]))).unwrap();
        let file = Some(Path::new("."));
        for gzip in [false, true] {
            let e = reader.open(file, true, gzip, false).err().unwrap();
            assert_eq!(e.class(), "java.lang.IllegalArgumentException");
            assert_eq!(
                reader.open(file, false, gzip, false).err().unwrap().class(),
                "picard.PicardException"
            );
            let e = reader.open(file, true, gzip, true).err().unwrap();
            assert_eq!(e.class(), RUNTIME_IO);
            let cause = e.getCause().unwrap().toString();
            assert_eq!(cause, "java.io.FileNotFoundException: . (Is a directory)");
            assert_eq!(e.getMessage().as_deref(), Some(&cause));
        }
    }
}
