//! Port of `picard/illumina/parser/readers/BclReader.java` (owner: T33A).
// Copyright (c) 2012 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]
use super::{
    super::{
        bcl_data::BclData, read_data::ReadData, read_structure::SharedInts, tile_index::TileIndex,
    },
    base_bcl_reader::{BaseBclReader, BclInput, io_exception, rethrown},
    bcl_index_reader::BclIndexReader,
    bcl_quality_evaluation_strategy::BclQualityEvaluationStrategy,
};
use crate::helpers::exceptions::{self, Outcome, raised};
use crate::helpers::paths::absolute_path;
use crate::picard::util::unsigned_type_util::u_int_to_long;
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use ruhtsjdk::htsjdk::samtools::{Defaults, util::zip::ZlibInflate};
use rupicard_jdk::java::{
    io::streams::{BufferedInput, FileInputStream, GzipInput, INFLATER_BUFFER_SIZE},
    lang::{
        j_str::JStr,
        throwable::{JResult, JavaException, ThrowableRef},
    },
};
use std::{
    fs::File,
    io::{self, Read},
    path::{Path, PathBuf},
    sync::Arc,
};

const HEADER_SIZE: usize = 4;
const QUEUE_SIZE: usize = 128;
const RUNTIME_IO: &str = "htsjdk.samtools.util.RuntimeIOException";
const PICARD: &str = "picard.PicardException";
const UNSUPPORTED: &str = "java.lang.UnsupportedOperationException";
pub type FileList<'a> = Option<&'a [Option<PathBuf>]>;

fn npe(text: &str) -> ThrowableRef {
    exceptions::null(text).into()
}
fn get_file<'a>(files: FileList<'a>, i: usize, parameter: &str) -> Outcome<Option<&'a Path>> {
    let files = files.ok_or_else(|| {
        npe(&format!(
            "Cannot invoke \"java.util.List.get(int)\" because \"{parameter}\" is null"
        ))
    })?;
    Ok(files
        .get(i)
        .ok_or_else(|| {
            raised(
                "java.lang.IndexOutOfBoundsException",
                format!("Index {i} out of bounds for length {}", files.len()),
            )
        })?
        .as_deref())
}
fn path_of(file: Option<&Path>) -> Outcome<PathBuf> {
    file.map(IOUtil::filePath).ok_or_else(|| {
        npe("Cannot invoke \"java.io.File.getAbsolutePath()\" because \"file\" is null")
    })
}
fn size(file: Option<&Path>) -> Outcome<(PathBuf, i64)> {
    let path =
        IOUtil::filePath(file.ok_or_else(|| {
            npe("Cannot invoke \"java.io.File.length()\" because \"file\" is null")
        })?);
    let n = path.metadata().map_or(0, |m| m.len() as i64) - HEADER_SIZE as i64;
    Ok((path, n))
}
fn wrong_size(path: &Path, expected: i32, actual: i64) -> ThrowableRef {
    raised(
        PICARD,
        format!(
            "Expected {expected} in file {} but found {actual}",
            absolute_path(path).display()
        ),
    )
}
// Equivalence: EQP-READ-VALUES
/// The parts of a record that its consumer looks at. The reader always reads
/// every cycle and reports its poor qualities, but only stores what is wanted.
#[derive(Clone, Debug)]
pub struct Wanted {
    pub reads: Arc<[bool]>,
    pub qualities: bool,
}
impl Wanted {
    pub fn everything(reads: usize) -> Self {
        Self {
            reads: vec![true; reads].into(),
            qualities: true,
        }
    }
}

/// Picard queues up to 128 decoded clusters. This queue holds their raw
/// calls, one row of all cycles per cluster, and `next` decodes a row.
pub struct BclReader {
    pub base: BaseBclReader,
    calls: Vec<u8>,
    rows: std::ops::Range<usize>,
    buffer: [u8; QUEUE_SIZE],
    wanted: Wanted,
}

impl BclReader {
    pub fn new(
        files: FileList<'_>,
        lengths: Option<SharedInts>,
        strategy: Option<Arc<BclQualityEvaluationStrategy>>,
        seekable: bool,
    ) -> Outcome<Self> {
        let mut reader = Self::empty(BaseBclReader::new(lengths, strategy)?);
        for i in 0..reader.base.streams.len() {
            let Some(file) = get_file(files, i, "bclsForOneTile")? else {
                reader.close();
                return Err(raised(
                    RUNTIME_IO,
                    format!("Could not find BCL file for cycle {i}"),
                ));
            };
            reader.open_cycle(file, i, seekable, false)?;
        }
        Ok(reader)
    }

    fn empty(base: BaseBclReader) -> Self {
        Self {
            calls: vec![0; QUEUE_SIZE * base.cycles as usize],
            rows: 0..0,
            buffer: [0; QUEUE_SIZE],
            wanted: Wanted::everything(base.numReads as usize),
            base,
        }
    }

    pub fn setWanted(&mut self, wanted: Wanted) {
        self.wanted = wanted;
    }

    pub fn isGzipped(file: Option<&Path>) -> Outcome<bool> {
        Ok(absolute_path(&path_of(file)?)
            .as_os_str()
            .as_encoded_bytes()
            .ends_with(b".gz"))
    }

    pub fn isBlockGzipped(file: Option<&Path>) -> Outcome<bool> {
        Ok(absolute_path(&path_of(file)?)
            .as_os_str()
            .as_encoded_bytes()
            .ends_with(b".bgzf"))
    }

    pub fn getNumberOfClusters(file: Option<&Path>) -> Outcome<i64> {
        let bgzf = Self::isBlockGzipped(file)?;
        let path = path_of(file)?;
        let full = absolute_path(&path);
        if bgzf {
            let tmp = BaseBclReader::withoutStrategy(Some([].into()))?;
            let mut stream = tmp.open(Some(&path), false, false, true)?;
            let result = Self::countHeader(&full, |header| stream.read(header));
            let _ = stream.close();
            return result;
        }
        let bad = |cause: JavaException| {
            let detail = cause
                .message
                .as_ref()
                .map_or("null".into(), JStr::to_string);
            let message = format!(
                "Could not open file {} to get its cluster count: {detail}",
                full.display()
            );
            exceptions::caused(exceptions::picard_error(message), cause)
        };
        let missing = |error: &io::Error| bad(exceptions::file_not_found(&path, error));
        if path.is_dir() {
            return Err(missing(&io::ErrorKind::IsADirectory.into()));
        }
        let input = File::open(&path).map_err(|e| missing(&e))?;
        let file = BufferedInput::new(FileInputStream(input), Defaults::BUFFER_SIZE as usize)
            .map_err(|e| bad(io_exception(e)))?;
        // Only this static method has the inflater's default size, over the file buffer. It
        // issues exactly one header read.
        let mut reader: Box<dyn Read> = if Self::isGzipped(Some(&path))? {
            let gzip = GzipInput::new(file, INFLATER_BUFFER_SIZE, ZlibInflate::new());
            Box::new(gzip.map_err(|e| bad(io_exception(e)))?)
        } else {
            Box::new(file)
        };
        Self::countHeader(&full, |header| {
            reader
                .read(header)
                .map(|n| if n == 0 { -1 } else { n as i32 })
                .map_err(io_exception)
        })
    }

    fn countHeader(file: &Path, read: impl FnOnce(&mut [u8]) -> JResult<i32>) -> Outcome<i64> {
        let mut header = [0; HEADER_SIZE];
        let n = read(&mut header).map_err(|e| {
            let text = format!("Unable to read header for file ({})", file.display());
            rethrown(e, PICARD, text)
        })?;
        if n != HEADER_SIZE as i32 {
            return Err(raised(
                PICARD,
                format!("Malformed file, expected header of size {HEADER_SIZE} but received {n}"),
            ));
        }
        Ok(u_int_to_long(i32::from_le_bytes(header)))
    }

    pub fn single(
        file: Option<&Path>,
        strategy: Option<Arc<BclQualityEvaluationStrategy>>,
        seekable: bool,
    ) -> Outcome<Self> {
        let mut reader = Self::empty(BaseBclReader::new(Some([1].into()), strategy)?);
        let file = file.ok_or_else(|| {
            npe("Cannot invoke \"java.io.File.getName()\" because \"bclFile\" is null")
        })?;
        reader.open_cycle(file, 0, seekable, true)?;
        Ok(reader)
    }

    fn open_cycle(&mut self, file: &Path, i: usize, seekable: bool, single: bool) -> Outcome {
        let path = IOUtil::filePath(file);
        let name = path.as_os_str().as_encoded_bytes();
        let gz = name.ends_with(b".gz");
        let bgzf = name.ends_with(b".bgzf");
        let mut stream = self.base.open(Some(&path), seekable, gz, bgzf)?;
        let mut header = [0; HEADER_SIZE];
        let n = stream.read(&mut header).map_err(|e| {
            let (class, text) = if single {
                let path = absolute_path(&path);
                (
                    PICARD,
                    format!("IOException opening file {}", path.display()),
                )
            } else {
                (RUNTIME_IO, e.to_string())
            };
            rethrown(e, class, text)
        })?;
        if n != HEADER_SIZE as i32 {
            if !single {
                self.close();
            }
            return Err(raised(
                RUNTIME_IO,
                format!(
                    "BCL {} has invalid header structure.",
                    absolute_path(&path).display()
                ),
            ));
        }
        let count = i32::from_le_bytes(header);
        self.base.numClustersPerCycle[i] = count;
        if !bgzf && !gz {
            self.assertProperFileStructure(Some(&path), count, Some(&mut stream))?;
        }
        self.base.streams[i] = Some(stream);
        self.base.streamFiles[i] = Some(path);
        Ok(())
    }

    pub fn getNumClusters(&self) -> JResult<i32> {
        self.base.getNumClusters()
    }

    pub fn assertProperFileStructure(
        &self,
        file: Option<&Path>,
        num: i32,
        stream: Option<&mut BclInput>,
    ) -> Outcome {
        let (path, actual) = size(file)?;
        if actual != i64::from(num) {
            if let Some(stream) = stream {
                let _ = stream.close();
            }
            return Err(wrong_size(&path, num, actual));
        }
        Ok(())
    }

    pub fn close(&mut self) {
        for stream in self.base.streams.iter_mut().flatten() {
            let _ = stream.close();
        }
    }

    pub fn hasNext(&mut self) -> Outcome<bool> {
        if self.rows.is_empty() {
            self.advance()?;
        }
        Ok(!self.rows.is_empty())
    }

    pub fn assertFile(&self, file: Option<&Path>) -> Outcome {
        let (path, actual) = size(file)?;
        let count = self.getNumClusters()?;
        if i64::from(count) != actual {
            return Err(wrong_size(&path, count, actual));
        }
        Ok(())
    }
    // Equivalence: EQP-READ-VALUES
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> Outcome<BclData> {
        if !self.hasNext()? {
            return Err(raised(
                "java.lang.IllegalStateException",
                "next() called on BclReader that has no more items.",
            ));
        }
        let cycles = self.base.cycles as usize;
        let row = self.rows.next().expect("hasNext checked the queue") * cycles;
        let mut calls = &self.calls[row..row + cycles];
        let lengths = self.base.outputLengths.iter();
        let mut reads = Vec::with_capacity(lengths.len());
        for (&length, &wanted) in lengths.zip(&*self.wanted.reads) {
            let (read, rest) = calls.split_at(length as usize);
            calls = rest;
            let mut data = ReadData::new();
            if wanted {
                let decode = BaseBclReader::decodeBasecall;
                data.set_bases(Some(read.iter().map(|&call| decode(call).0).collect()));
                if self.wanted.qualities {
                    data.set_qualities(Some(read.iter().map(|&call| decode(call).1).collect()));
                }
            }
            reads.push(data);
        }
        Ok(BclData { reads })
    }

    pub fn remove(&mut self) -> JResult<()> {
        Err(exceptions::without_message(UNSUPPORTED))
    }

    fn read_cycle(&mut self, idx: usize, len: usize) -> Outcome<i32> {
        let count = self.base.streams.len();
        let slot = self.base.streams.get_mut(idx).ok_or_else(|| {
            raised(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!("Index {idx} out of bounds for length {count}"),
            )
        })?;
        let stream = slot.as_mut().ok_or_else(|| {
            let message = if idx == 0 {
                r#"Cannot invoke "java.io.InputStream.read(byte[])" because "this.streams[0]" is null"#
            } else {
                concat!(
                    r#"Cannot invoke "java.io.InputStream.read(byte[], int, int)" "#,
                    r#"because "this.streams[totalCycleCount]" is null"#
                )
            };
            npe(message)
        })?;
        stream.read(&mut self.buffer[..len]).map_err(|e| {
            if !exceptions::is_subclass(e.class, "java.io.IOException") {
                return e.into();
            }
            let Some(path) = self.base.streamFiles.get(idx).and_then(Option::as_deref) else {
                return npe(concat!(
                    r#"Cannot invoke "java.io.File.getAbsolutePath()" "#,
                    r#"because "this.streamFiles[totalCycleCount]" is null"#
                ));
            };
            let text = format!(
                "Error while reading from BCL file for cycle {}. Offending file on disk is {}",
                idx + 1,
                absolute_path(path).display()
            );
            rethrown(e, RUNTIME_IO, text)
        })
    }

    pub fn advance(&mut self) -> Outcome {
        let n = self.read_cycle(0, QUEUE_SIZE)?;
        if n == -1 {
            return Ok(());
        }
        let rows = n as usize;
        self.updateClusterBclDatas(rows, 0)?;
        for cycle in 1..self.base.cycles as usize {
            // The reference runs with assertions disabled. On a short
            // secondary read the untouched tail of the prior buffer survives.
            self.read_cycle(cycle, rows)?;
            self.updateClusterBclDatas(rows, cycle)?;
        }
        self.rows = 0..rows;
        Ok(())
    }

    /// Distribute the calls of one cycle over the rows of their clusters.
    fn updateClusterBclDatas(&mut self, rows: usize, cycle: usize) -> Outcome {
        let calls = &self.buffer[..rows];
        self.base.logPoorQualities(calls)?;
        let cycles = self.base.cycles as usize;
        for (row, &call) in self.calls.chunks_exact_mut(cycles).zip(calls) {
            row[cycle] = call;
        }
        Ok(())
    }

    pub fn makeSeekable(
        files: FileList<'_>,
        strategy: Option<Arc<BclQualityEvaluationStrategy>>,
        lengths: Option<SharedInts>,
    ) -> Outcome<Self> {
        Self::new(files, lengths, strategy, true)
    }

    pub fn seek(
        &mut self,
        files: FileList<'_>,
        index: Option<&TileIndex>,
        tile: i32,
    ) -> Outcome<i32> {
        let mut clusters = 0;
        // Picard does not discard prefetched data when changing the virtual offset.
        for (count, input) in self.base.streams.iter_mut().enumerate() {
            let index = index.ok_or_else(|| {
                npe(concat!(
                    r#"Cannot invoke "picard.illumina.parser.TileIndex.findTile(int)" "#,
                    r#"because "tileIndex" is null"#
                ))
            })?;
            let record = index.find_tile(tile)?;
            let mut bci = BclIndexReader::try_new(get_file(files, count, "files")?)?;
            let ptr = bci.get(record.get_zero_based_tile_number())?;
            let stream = input
                .as_mut()
                .filter(|v| v.is_bgzf())
                .ok_or_else(|| raised(UNSUPPORTED, "Seeking only allowed on bzgf"))?;
            if index.get_num_tiles() != bci.get_num_tiles() {
                return Err(raised(
                    PICARD,
                    format!(
                        "{}.getNumTiles({}) != {}.getNumTiles({})",
                        absolute_path(index.get_file()).display(),
                        index.get_num_tiles(),
                        absolute_path(bci.get_bci_file()).display(),
                        bci.get_num_tiles()
                    ),
                ));
            }
            stream
                .seek(ptr)
                .map_err(|e| rethrown(e, PICARD, format!("Problem seeking to {ptr}")))?;
            clusters = record.get_num_clusters_in_tile();
        }
        Ok(clusters)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn suffix_matches_the_absolute_path_case_sensitively() {
        for (name, gz, bgzf) in [
            ("read.gz", true, false),
            ("read.bgzf", false, true),
            ("a.gz/x", false, false),
            ("read.GZ", false, false),
            ("read.gz///", true, false),
            (".gz", true, false),
        ] {
            let p = Some(Path::new(name));
            assert_eq!(BclReader::isGzipped(p).unwrap(), gz);
            assert_eq!(BclReader::isBlockGzipped(p).unwrap(), bgzf);
        }
        assert_eq!(
            BclReader::isGzipped(None).unwrap_err().class(),
            "java.lang.NullPointerException"
        );
    }

    #[test]
    fn empty_filename_uses_current_directory_without_appending_a_separator() {
        let cwd = std::env::current_dir().unwrap();
        let err = BclReader::getNumberOfClusters(Some(Path::new(""))).unwrap_err();
        assert_eq!(err.class(), PICARD);
        assert_eq!(
            err.getMessage().unwrap().to_string(),
            format!(
                "Could not open file {} to get its cluster count:  (No such file or directory)",
                cwd.display()
            )
        );
    }

    #[test]
    fn static_count_promotes_unsigned_but_instance_count_is_signed() {
        let n = BclReader::countHeader(Path::new("example"), |b| {
            b.copy_from_slice(&(-1i32).to_le_bytes());
            Ok(4)
        })
        .unwrap();
        assert_eq!(n, 4294967295);
        let mut base = BaseBclReader::withoutStrategy(Some([1].into())).unwrap();
        base.numClustersPerCycle[0] = -1;
        assert_eq!(BclReader::empty(base).getNumClusters().unwrap(), -1);
    }

    #[test]
    fn static_count_preserves_short_first_reads_and_runtime_errors() {
        let p = Path::new("example");
        for n in [-1, 0, 1, 2, 3] {
            let err = BclReader::countHeader(p, |_| Ok(n)).unwrap_err();
            assert_eq!(err.class(), PICARD);
            assert_eq!(
                err.getMessage().unwrap().to_string(),
                format!("Malformed file, expected header of size 4 but received {n}")
            );
        }
        let err =
            BclReader::countHeader(p, |_| Err(exceptions::error(RUNTIME_IO, "test"))).unwrap_err();
        assert_eq!(err.class(), RUNTIME_IO);
    }

    #[test]
    fn close_and_seek_leave_queued_data_intact() {
        let mut r = BclReader::empty(BaseBclReader::withoutStrategy(Some([2, 1].into())).unwrap());
        r.calls[..3].copy_from_slice(&[0, 0xa1, 7]);
        r.rows = 0..1;
        r.wanted.reads = [true, false].into();
        r.close();
        assert!(r.hasNext().unwrap());
        let data = r.next().unwrap();
        assert_eq!(data.reads[0].get_bases(), Some(&b"NC"[..]));
        assert_eq!(data.reads[0].get_qualities(), Some(&[2, 40][..]));
        assert_eq!(data.reads[1].get_bases(), None);
        assert_eq!(
            r.hasNext().unwrap_err().class(),
            "java.lang.NullPointerException"
        );
        assert_eq!(r.remove().unwrap_err().class, UNSUPPORTED);
    }

    #[test]
    fn a_damaged_file_is_reported_with_the_cause() {
        let folder = std::env::temp_dir().join(format!("damaged-{}", std::process::id()));
        std::fs::create_dir(&folder).unwrap();
        let file = folder.join("s_1_1101.bcl.gz");
        let name = file.display().to_string();
        let open = || {
            let mut reader = BclReader::new(
                Some(&[Some(file.clone())]),
                Some([1].into()),
                Some(Arc::new(BclQualityEvaluationStrategy::new(2))),
                false,
            )?;
            reader.hasNext()
        };
        let trace = |e: ThrowableRef| crate::helpers::uncaught::describe(&e);
        let count = || trace(BclReader::getNumberOfClusters(Some(&file)).unwrap_err());

        std::fs::create_dir(&file).unwrap();
        let cause = format!("java.io.FileNotFoundException: {name} (Is a directory)");
        assert_eq!(
            trace(open().unwrap_err()),
            format!("{PICARD}: File not found: ({name})\nCaused by: {cause}")
        );
        assert_eq!(
            count(),
            format!(
                "{PICARD}: Could not open file {name} to get its cluster count: \
                 {name} (Is a directory)\nCaused by: {cause}"
            )
        );
        std::fs::remove_dir(&file).unwrap();

        std::fs::write(&file, "no gzip file").unwrap();
        let cause = "java.util.zip.ZipException: Not in GZIP format";
        assert_eq!(
            trace(open().unwrap_err()),
            format!("{PICARD}: Error reading file: ({name})\nCaused by: {cause}")
        );
        assert_eq!(
            count(),
            format!(
                "{PICARD}: Could not open file {name} to get its cluster count: \
                 Not in GZIP format\nCaused by: {cause}"
            )
        );

        // Two clusters, and only one of them is there.
        std::fs::write(&file, compressed(&[2, 0, 0, 0, 5, 6], 1)).unwrap();
        let cause = "java.io.EOFException: Unexpected end of ZLIB input stream";
        assert_eq!(
            trace(open().unwrap_err()),
            format!(
                "{RUNTIME_IO}: Error while reading from BCL file for cycle 1. \
                 Offending file on disk is {name}\nCaused by: {cause}"
            )
        );
        // A header that ends too early
        std::fs::write(&file, &compressed(&[2, 0, 0, 0], 0)[..15]).unwrap();
        assert_eq!(
            trace(open().unwrap_err()),
            format!("{RUNTIME_IO}: {cause}\nCaused by: {cause}")
        );
        std::fs::remove_dir_all(folder).unwrap();
    }

    /// SplitMix64
    struct Random(u64);
    impl Random {
        fn below(&mut self, n: usize) -> usize {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            ((z ^ (z >> 31)) % n as u64) as usize
        }
        fn pick<T: Copy>(&mut self, values: &[T]) -> T {
            values[self.below(values.len())]
        }
    }

    /// A gzip stream with one stored block that ends too early if `lost` is not 0
    fn compressed(bytes: &[u8], lost: usize) -> Vec<u8> {
        let length = bytes.len() as u16;
        let mut file = vec![0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 0xff, 1];
        file.extend(length.to_le_bytes());
        file.extend((!length).to_le_bytes());
        file.extend(&bytes[..bytes.len() - lost]);
        file
    }

    #[test]
    fn a_reader_tells_nothing_of_what_it_leaves_out() {
        let folder = std::env::temp_dir().join(format!("wanted-{}", std::process::id()));
        std::fs::create_dir(&folder).unwrap();
        let mut random = Random(1);
        let (mut left_out, mut failed, mut poor) = (0, 0, 0);
        for round in 0..150 {
            let lengths: Vec<i32> = (0..1 + random.below(4))
                .map(|_| 1 + random.below(4) as i32)
                .collect();
            let cycles = lengths.iter().sum::<i32>() as usize;
            let clusters = random.pick(&[1, 5, 128, 129, 300]);
            // Often the bytes of one cycle end too early.
            let short = random.below(2 * cycles);
            let files: Vec<_> = (0..cycles)
                .map(|cycle| {
                    let mut bytes = (clusters as i32).to_le_bytes().to_vec();
                    bytes.extend((0..clusters).map(|_| {
                        // A quality below 2 is poor.
                        let values = random.pick(&[256, 256, 16]);
                        random.below(values) as u8
                    }));
                    let packed = cycle == short || random.below(3) == 0;
                    let lost = if cycle == short {
                        1 + random.below(clusters)
                    } else {
                        0
                    };
                    let name = format!("{cycle}.bcl{}", if packed { ".gz" } else { "" });
                    let bytes = if packed {
                        compressed(&bytes, lost)
                    } else {
                        bytes
                    };
                    let path = folder.join(name);
                    std::fs::write(&path, bytes).unwrap();
                    Some(path)
                })
                .collect();
            let wanted = Wanted {
                reads: lengths.iter().map(|_| random.below(2) == 0).collect(),
                qualities: random.below(2) == 0,
            };
            let run = |wanted: Option<&Wanted>| {
                let strategy = Arc::new(BclQualityEvaluationStrategy::new(2));
                let shared = Some(lengths.clone().into());
                let mut reader =
                    BclReader::new(Some(&files), shared, Some(Arc::clone(&strategy)), false)
                        .unwrap();
                if let Some(wanted) = wanted {
                    reader.setWanted(wanted.clone());
                }
                let mut rows = Vec::new();
                let error = loop {
                    match reader.hasNext() {
                        Ok(true) => rows.push(reader.next().unwrap()),
                        Ok(false) => break None,
                        Err(error) => break Some(format!("{error:?}")),
                    }
                };
                reader.close();
                (rows, error, strategy.getPoorQualityFrequencies())
            };
            let [all, found] = [None, Some(&wanted)].map(run);
            assert_eq!((&found.1, &found.2), (&all.1, &all.2), "round {round}");
            assert_eq!(found.0.len(), all.0.len(), "round {round}");
            for (found, all) in found.0.iter().zip(&all.0) {
                let reads = found.reads.iter().zip(&all.reads);
                for ((found, all), (&is_wanted, &length)) in
                    reads.zip(wanted.reads.iter().zip(&lengths))
                {
                    let [bases, qualities] = [all.get_bases(), all.get_qualities()];
                    let sizes = [bases, qualities].map(|values| values.unwrap().len());
                    assert_eq!(sizes, [length as usize; 2]);
                    assert_eq!(found.get_bases(), bases.filter(|_| is_wanted));
                    let is_wanted = is_wanted && wanted.qualities;
                    assert_eq!(found.get_qualities(), qualities.filter(|_| is_wanted));
                    left_out += usize::from(!is_wanted);
                }
            }
            failed += usize::from(all.1.is_some());
            poor += usize::from(!all.2.is_empty());
            files
                .iter()
                .flatten()
                .for_each(|file| std::fs::remove_file(file).unwrap());
        }
        std::fs::remove_dir(folder).unwrap();
        assert!(
            left_out > 5_000 && failed > 50 && poor > 50,
            "{left_out} {failed} {poor}"
        );
    }
}
