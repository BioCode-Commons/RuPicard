//! Port of `picard/illumina/parser/readers/BclReader.java` (owner: T33A).
// Copyright (c) 2012 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]
use super::{
    super::{bcl_data::BclData, read_structure::SharedInts, tile_index::TileIndex},
    base_bcl_reader::{BaseBclReader, BclInput},
    bcl_index_reader::BclIndexReader,
    bcl_quality_evaluation_strategy::BclQualityEvaluationStrategy,
    m_map_backed_iterator_factory::{absolute_path as absolute_nonempty, file_path},
};
use crate::picard::util::unsigned_type_util::u_int_to_long;
use ruhtsjdk::htsjdk::samtools::Defaults;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use rupicard_zlib::gzip_input::GzipReader;
use std::{
    cell::RefCell,
    collections::VecDeque,
    fs::File,
    io::{self, BufReader, Read},
    path::{Path, PathBuf},
    rc::Rc,
    sync::Arc,
};

const HEADER_SIZE: usize = 4;
const QUEUE_SIZE: usize = 128;
const RUNTIME_IO: &str = "htsjdk.samtools.util.RuntimeIOException";
const PICARD: &str = "picard.PicardException";
const UNSUPPORTED: &str = "java.lang.UnsupportedOperationException";
pub type FileList<'a> = Option<&'a [Option<PathBuf>]>;

fn exception(class: &'static str, text: impl Into<String>) -> JavaException {
    JavaException {
        class,
        message: Some(text.into().into()),
    }
}
fn npe(text: &str) -> JavaException {
    exception("java.lang.NullPointerException", text)
}
fn checked(e: &JavaException) -> bool {
    matches!(
        e.class,
        "java.io.IOException"
            | "java.io.EOFException"
            | "java.util.zip.ZipException"
            | "java.io.FileNotFoundException"
    )
}
fn get_file<'a>(files: FileList<'a>, i: usize, parameter: &str) -> JResult<Option<&'a Path>> {
    let files = files.ok_or_else(|| {
        npe(&format!(
            "Cannot invoke \"java.util.List.get(int)\" because \"{parameter}\" is null"
        ))
    })?;
    Ok(files
        .get(i)
        .ok_or_else(|| {
            exception(
                "java.lang.IndexOutOfBoundsException",
                format!("Index {i} out of bounds for length {}", files.len()),
            )
        })?
        .as_deref())
}
// java.io.File resolves the empty name to user.dir without a trailing slash.
fn absolute_path(path: &Path) -> PathBuf {
    if path.as_os_str().is_empty() {
        std::env::current_dir().unwrap_or_default()
    } else {
        absolute_nonempty(path)
    }
}

fn path_of(file: Option<&Path>) -> JResult<PathBuf> {
    file.map(file_path).ok_or_else(|| {
        npe("Cannot invoke \"java.io.File.getAbsolutePath()\" because \"file\" is null")
    })
}
fn size(file: Option<&Path>) -> JResult<(PathBuf, i64)> {
    let path =
        file_path(file.ok_or_else(|| {
            npe("Cannot invoke \"java.io.File.length()\" because \"file\" is null")
        })?);
    let n = path.metadata().map_or(0, |m| m.len() as i64) - HEADER_SIZE as i64;
    Ok((path, n))
}
fn wrong_size(path: &Path, expected: i32, actual: i64) -> JavaException {
    exception(
        PICARD,
        format!(
            "Expected {expected} in file {} but found {actual}",
            absolute_path(path).display()
        ),
    )
}
pub struct BclReader {
    pub base: BaseBclReader,
    queue: VecDeque<BclData>,
    buffer: [u8; QUEUE_SIZE],
}

impl BclReader {
    pub fn new(
        files: FileList<'_>,
        lengths: Option<SharedInts>,
        strategy: Option<Arc<BclQualityEvaluationStrategy>>,
        seekable: bool,
    ) -> JResult<Self> {
        let mut reader = Self::empty(BaseBclReader::new(lengths, strategy)?);
        for i in 0..reader.base.streams.len() {
            let Some(file) = get_file(files, i, "bclsForOneTile")? else {
                reader.close();
                return Err(exception(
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
            base,
            queue: VecDeque::with_capacity(QUEUE_SIZE),
            buffer: [0; QUEUE_SIZE],
        }
    }

    pub fn isGzipped(file: Option<&Path>) -> JResult<bool> {
        Ok(absolute_path(&path_of(file)?)
            .as_os_str()
            .as_encoded_bytes()
            .ends_with(b".gz"))
    }

    pub fn isBlockGzipped(file: Option<&Path>) -> JResult<bool> {
        Ok(absolute_path(&path_of(file)?)
            .as_os_str()
            .as_encoded_bytes()
            .ends_with(b".bgzf"))
    }

    pub fn getNumberOfClusters(file: Option<&Path>) -> JResult<i64> {
        let bgzf = Self::isBlockGzipped(file)?;
        let path = path_of(file)?;
        let full = absolute_path(&path);
        if bgzf {
            let tmp = BaseBclReader::withoutStrategy(Some(Rc::new(RefCell::new(Vec::new()))))?;
            let mut stream = tmp.open(Some(&path), false, false, true)?;
            let result = Self::countHeader(&full, |header| stream.read(header));
            let _ = stream.close();
            return result;
        }
        let bad = |detail: String| {
            exception(
                PICARD,
                format!(
                    "Could not open file {} to get its cluster count: {detail}",
                    full.display()
                ),
            )
        };
        let missing = |description: &str| bad(format!("{} ({description})", path.display()));
        if path.is_dir() {
            return Err(missing("Is a directory"));
        }
        let input = File::open(&path).map_err(|err| {
            let text = err.to_string();
            missing(text.split(" (os error ").next().unwrap_or(&text))
        })?;
        let file = BufReader::with_capacity(Defaults::BUFFER_SIZE as usize, input);
        // Only this static method constructs a default (512-byte) inflater,
        // outside the file buffer. It issues exactly one header read.
        let mut reader: Box<dyn Read> = if Self::isGzipped(Some(&path))? {
            Box::new(GzipReader::new(file, 512).map_err(|e| {
                bad(if e.kind() == io::ErrorKind::UnexpectedEof {
                    "null".to_owned()
                } else {
                    e.to_string()
                })
            })?)
        } else {
            Box::new(file)
        };
        Self::countHeader(&full, |header| {
            reader
                .read(header)
                .map(|n| if n == 0 { -1 } else { n as i32 })
                .map_err(|e| exception("java.io.IOException", e.to_string()))
        })
    }

    fn countHeader(file: &Path, read: impl FnOnce(&mut [u8]) -> JResult<i32>) -> JResult<i64> {
        let mut header = [0; HEADER_SIZE];
        let n = read(&mut header).map_err(|e| {
            if checked(&e) {
                exception(
                    PICARD,
                    format!("Unable to read header for file ({})", file.display()),
                )
            } else {
                e
            }
        })?;
        if n != HEADER_SIZE as i32 {
            return Err(exception(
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
    ) -> JResult<Self> {
        let mut reader = Self::empty(BaseBclReader::new(
            Some(Rc::new(RefCell::new(vec![1]))),
            strategy,
        )?);
        let file = file.ok_or_else(|| {
            npe("Cannot invoke \"java.io.File.getName()\" because \"bclFile\" is null")
        })?;
        reader.open_cycle(file, 0, seekable, true)?;
        Ok(reader)
    }

    fn open_cycle(&mut self, file: &Path, i: usize, seekable: bool, single: bool) -> JResult<()> {
        let path = file_path(file);
        let name = path.as_os_str().as_encoded_bytes();
        let gz = name.ends_with(b".gz");
        let bgzf = name.ends_with(b".bgzf");
        let mut stream = self.base.open(Some(&path), seekable, gz, bgzf)?;
        let mut header = [0; HEADER_SIZE];
        let n = stream.read(&mut header).map_err(|e| {
            if !checked(&e) {
                return e;
            }
            if single {
                return exception(
                    PICARD,
                    format!(
                        "IOException opening file {}",
                        absolute_path(&path).display()
                    ),
                );
            }
            let mut text = e.class.to_owned();
            if let Some(m) = e.message {
                text.push_str(": ");
                text.push_str(&m.to_string());
            }
            exception(RUNTIME_IO, text)
        })?;
        if n != HEADER_SIZE as i32 {
            if !single {
                self.close();
            }
            return Err(exception(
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
    ) -> JResult<()> {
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

    pub fn hasNext(&mut self) -> JResult<bool> {
        if self.queue.is_empty() {
            self.advance()?;
        }
        Ok(!self.queue.is_empty())
    }

    pub fn assertFile(&self, file: Option<&Path>) -> JResult<()> {
        let (path, actual) = size(file)?;
        let count = self.getNumClusters()?;
        if i64::from(count) != actual {
            return Err(wrong_size(&path, count, actual));
        }
        Ok(())
    }
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> JResult<BclData> {
        if self.hasNext()? {
            return Ok(self.queue.pop_front().expect("hasNext checked the queue"));
        }
        Err(exception(
            "java.lang.IllegalStateException",
            "next() called on BclReader that has no more items.",
        ))
    }

    pub fn remove(&mut self) -> JResult<()> {
        Err(JavaException {
            class: UNSUPPORTED,
            message: None,
        })
    }

    fn read_cycle(&mut self, idx: usize, len: usize) -> JResult<i32> {
        let count = self.base.streams.len();
        let slot = self.base.streams.get_mut(idx).ok_or_else(|| {
            exception(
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
            if !checked(&e) {
                return e;
            }
            let Some(path) = self.base.streamFiles.get(idx).and_then(Option::as_deref) else {
                return npe(concat!(
                    r#"Cannot invoke "java.io.File.getAbsolutePath()" "#,
                    r#"because "this.streamFiles[totalCycleCount]" is null"#
                ));
            };
            exception(
                RUNTIME_IO,
                format!(
                    "Error while reading from BCL file for cycle {}. Offending file on disk is {}",
                    idx + 1,
                    absolute_path(path).display()
                ),
            )
        })
    }

    pub fn advance(&mut self) -> JResult<()> {
        let n = self.read_cycle(0, QUEUE_SIZE)?;
        if n == -1 {
            return Ok(());
        }
        let mut data = Vec::with_capacity(n as usize);
        for _ in 0..n {
            data.push(BclData::new(Some(&self.base.outputLengths.borrow()))?);
        }
        self.updateClusterBclDatas(&data, 0, 0)?;
        let mut idx = 1;
        for read in 0..self.base.numReads {
            let len = self.base.outputLengths.borrow()[read as usize];
            let first = i32::from(read == 0);
            for cycle in first..len {
                // The reference runs with assertions disabled. On a short
                // secondary read the untouched tail of the prior buffer survives.
                self.read_cycle(idx, data.len())?;
                idx += 1;
                self.updateClusterBclDatas(&data, read, cycle)?;
            }
        }
        self.queue.extend(data);
        Ok(())
    }

    fn updateClusterBclDatas(&self, data: &[BclData], read: i32, cycle: i32) -> JResult<()> {
        for (row, b) in data.iter().zip(&self.buffer) {
            self.base
                .decodeBasecall(Some(row), read, cycle, i32::from(*b))?;
        }
        Ok(())
    }

    pub fn makeSeekable(
        files: FileList<'_>,
        strategy: Option<Arc<BclQualityEvaluationStrategy>>,
        lengths: Option<SharedInts>,
    ) -> JResult<Self> {
        Self::new(files, lengths, strategy, true)
    }

    pub fn seek(
        &mut self,
        files: FileList<'_>,
        index: Option<&TileIndex>,
        tile: i32,
    ) -> JResult<i32> {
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
                .ok_or_else(|| exception(UNSUPPORTED, "Seeking only allowed on bzgf"))?;
            if index.get_num_tiles() != bci.get_num_tiles() {
                return Err(exception(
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
            stream.seek(ptr).map_err(|e| {
                if checked(&e) {
                    exception(PICARD, format!("Problem seeking to {ptr}"))
                } else {
                    e
                }
            })?;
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
            BclReader::isGzipped(None).unwrap_err().class,
            "java.lang.NullPointerException"
        );
    }

    #[test]
    fn empty_filename_uses_current_directory_without_appending_a_separator() {
        let cwd = std::env::current_dir().unwrap();
        let err = BclReader::getNumberOfClusters(Some(Path::new(""))).unwrap_err();
        assert_eq!(err.class, PICARD);
        assert_eq!(
            err.message.unwrap().to_string(),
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
        let mut base =
            BaseBclReader::withoutStrategy(Some(Rc::new(RefCell::new(vec![1])))).unwrap();
        base.numClustersPerCycle[0] = -1;
        assert_eq!(BclReader::empty(base).getNumClusters().unwrap(), -1);
    }

    #[test]
    fn static_count_preserves_short_first_reads_and_runtime_errors() {
        let p = Path::new("example");
        for n in [-1, 0, 1, 2, 3] {
            let err = BclReader::countHeader(p, |_| Ok(n)).unwrap_err();
            assert_eq!(err.class, PICARD);
            assert_eq!(
                err.message.unwrap().to_string(),
                format!("Malformed file, expected header of size 4 but received {n}")
            );
        }
        let err = BclReader::countHeader(p, |_| Err(exception(RUNTIME_IO, "test"))).unwrap_err();
        assert_eq!(err.class, RUNTIME_IO);
    }

    #[test]
    fn close_and_seek_leave_queued_data_intact() {
        let mut r =
            BclReader::new(None, Some(Rc::new(RefCell::new(Vec::new()))), None, false).unwrap();
        r.queue.push_back(BclData::new(Some(&[2])).unwrap());
        assert_eq!(r.seek(None, None, 1).unwrap(), 0);
        r.close();
        assert!(r.hasNext().unwrap());
        assert_eq!(r.next().unwrap().bases.borrow().len(), 1);
        assert_eq!(
            r.hasNext().unwrap_err().class,
            "java.lang.ArrayIndexOutOfBoundsException"
        );
        assert_eq!(r.remove().unwrap_err().class, UNSUPPORTED);
    }
}
