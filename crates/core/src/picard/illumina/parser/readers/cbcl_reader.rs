//! Port of `picard/illumina/parser/readers/CbclReader.java` (owner: T33A).
#![allow(non_snake_case)]

use super::{
    super::{
        cbcl_data::CbclData,
        illumina_file_map::{FileRef, IlluminaFileMap},
        read_structure::SharedInts,
    },
    abstract_illumina_position_file_reader::PositionInfo,
    base_bcl_reader::{BaseBclReader, BclInput, CycleData, TileData},
    filter_file_reader::FilterFileReader,
    m_map_backed_iterator_factory::{ByteBuffer, absolute_path, file_path},
};
use rupicard_jdk::java::{
    lang::throwable::{JResult, JavaException, JdkUnsupported},
    util::{hash_map::HashMap, regex::pattern::Pattern},
};
use rupicard_zlib::gzip_input::GzipReader;
use std::{
    cell::RefCell,
    collections::BTreeMap,
    io::{self, Read},
    path::Path,
    rc::Rc,
};

type Shared<T> = Rc<RefCell<T>>;
pub type Locations = Shared<Vec<Option<Rc<PositionInfo>>>>;
pub type CycleArray = Shared<Vec<Option<Rc<CycleData>>>>;
pub type TileList = Shared<Vec<Rc<TileData>>>;
pub type TileMap = Shared<HashMap<i32, Option<TileList>>>;
type SurfaceFiles = BTreeMap<i32, BTreeMap<i32, FileRef>>;
type ResultOf<T> = Result<T, CbclFailure>;
const PICARD: &str = "picard.PicardException";
const RUNTIME_IO: &str = "htsjdk.samtools.util.RuntimeIOException";
const INITIAL_HEADER_SIZE: i32 = 6;
const PATTERN: &str = r"^.+C(\d{1,4}).+L(\d{1,3})_(\d).cbcl$";

#[derive(Debug)]
pub enum CbclFailure {
    Java(JavaException),
    Unsupported(JdkUnsupported),
}
impl From<JavaException> for CbclFailure {
    fn from(e: JavaException) -> Self {
        Self::Java(e)
    }
}
impl From<JdkUnsupported> for CbclFailure {
    fn from(e: JdkUnsupported) -> Self {
        Self::Unsupported(e)
    }
}
fn error(class: &'static str, message: impl Into<String>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into().into()),
    }
}
fn null(message: &str) -> JavaException {
    error("java.lang.NullPointerException", message)
}
fn bounds(i: usize, n: usize) -> JavaException {
    error(
        "java.lang.ArrayIndexOutOfBoundsException",
        format!("Index {i} out of bounds for length {n}"),
    )
}
fn exhausted() -> JavaException {
    JavaException {
        class: "java.util.NoSuchElementException",
        message: None,
    }
}
fn array_size(n: i32) -> JResult<usize> {
    if n >= i32::MAX - 1 {
        return Err(error(
            "java.lang.OutOfMemoryError",
            "Requested array size exceeds VM limit",
        ));
    }
    usize::try_from(n).map_err(|_| error("java.lang.NegativeArraySizeException", n.to_string()))
}
fn path_text(path: &Path) -> String {
    if path.as_os_str().is_empty() {
        std::env::current_dir()
            .unwrap_or_default()
            .display()
            .to_string()
    } else {
        absolute_path(&file_path(path)).display().to_string()
    }
}
fn missing_cycle() -> JavaException {
    null(r#"Cannot read field "tileInfo" because "this.cycleData[totalCycleCount]" is null"#)
}
fn no_cache() -> JavaException {
    null(r#"Cannot load from object array because "this.cachedTile" is null"#)
}
fn read_block(stream: &mut BclInput, size: usize) -> JResult<Option<Vec<u8>>> {
    // A regular CBCL input may advertise a much longer block than it has.
    // Bound the allocation by the remaining bytes and still do the short read.
    let available = stream.available()? as usize;
    let mut bytes = vec![0; size.min(available.saturating_add(1))];
    let n = stream.read(&mut bytes)?;
    Ok((n == size as i32).then_some(bytes))
}

pub struct CbclReader {
    pub base: BaseBclReader,
    cached_tile: Option<Vec<Option<Vec<u8>>>>,
    cached_position: Vec<usize>,
    tile_num: i32,
    tile_cached: bool,
    queue: Option<CbclData>,
    positions: Option<std::vec::IntoIter<Option<Rc<PositionInfo>>>>,
    locs: Option<Locations>,
    cycles: CycleArray,
    filter_files: Shared<IlluminaFileMap>,
    filters: BTreeMap<i32, Vec<bool>>,
    surfaces: SurfaceFiles,
    header_size: i32,
    all_tiles: TileMap,
    output_cycles: Option<SharedInts>,
}

impl CbclReader {
    pub fn new(
        cbcls: Option<&[Option<FileRef>]>,
        filter_file_map: Option<Shared<IlluminaFileMap>>,
        output_lengths: Option<SharedInts>,
        tile_num: i32,
        locs: Option<Locations>,
        output_cycles: Option<SharedInts>,
    ) -> ResultOf<Self> {
        let base = BaseBclReader::withoutStrategy(output_lengths)?;
        let filter_files = filter_file_map.ok_or_else(|| {
            null(concat!(
                r#"Cannot invoke "java.util.Map.containsKey(Object)" "#,
                r#"because "filterFileMap" is null"#
            ))
        })?;
        if !filter_files.borrow().contains_key(&tile_num) {
            return Err(error(
                PICARD,
                format!("Filter file for tile {tile_num} does not exist."),
            )
            .into());
        }
        let surfaces = Self::sortCbcls(cbcls)?;
        let n = base.cycles as usize;
        let mut all_tiles = HashMap::new();
        for i in 1..=base.cycles {
            all_tiles.put(i, Some(Rc::new(RefCell::new(Vec::new()))))?;
        }
        Ok(Self {
            base,
            cached_tile: Some(vec![None; n]),
            cached_position: vec![0; n],
            tile_num,
            tile_cached: false,
            queue: None,
            positions: None,
            locs,
            cycles: Rc::new(RefCell::new(vec![None; n])),
            filter_files,
            filters: BTreeMap::new(),
            surfaces,
            header_size: 0,
            all_tiles: Rc::new(RefCell::new(all_tiles)),
            output_cycles,
        })
    }

    pub fn readHeader(&mut self, tile_num: i32) -> ResultOf<()> {
        let result = self.read_surfaces(tile_num);
        match result {
            Err(CbclFailure::Java(e)) if e.class == "java.io.IOException" => {
                let detail = e
                    .message
                    .map_or_else(|| e.class.to_string(), |m| format!("{}: {m}", e.class));
                Err(error(RUNTIME_IO, detail).into())
            }
            other => other,
        }
    }

    fn read_surfaces(&mut self, tile_num: i32) -> ResultOf<()> {
        for (surface, files) in &self.surfaces {
            for i in 0..self.base.cycles as usize {
                let output = self
                    .output_cycles
                    .as_ref()
                    .ok_or_else(|| {
                        null(r#"Cannot load from int array because "this.outputCycles" is null"#)
                    })?
                    .borrow();
                let cycle = *output.get(i).ok_or_else(|| bounds(i, output.len()))?;
                let file=files.get(&cycle).ok_or_else(||error(PICARD,format!(
                    "Expected cbcl file for surface {surface} cycle {} but it was not found.",i+1)))?;
                let mut stream = self.base.open(Some(file), false, false, false)?;
                let invalid = || format!("BCL {} has invalid header structure.", path_text(file));
                let mut prefix = [0u8; INITIAL_HEADER_SIZE as usize];
                if stream.read(&mut prefix)? != INITIAL_HEADER_SIZE {
                    return Err(error(RUNTIME_IO, invalid()).into());
                }
                let version = i16::from_le_bytes([prefix[0], prefix[1]]);
                self.header_size = i32::from_le_bytes(prefix[2..].try_into().unwrap());
                let cap = self.header_size.wrapping_sub(INITIAL_HEADER_SIZE);
                if cap < 0 {
                    return Err(error(
                        "java.lang.IllegalArgumentException",
                        format!("capacity < 0: ({cap} < 0)"),
                    )
                    .into());
                }
                let raw = read_block(&mut stream, array_size(cap)?)?
                    .ok_or_else(|| error(PICARD, invalid()))?;
                let mut header = ByteBuffer::little_endian(raw);
                let bases = header.get()?;
                let qualities = header.get()?;
                // The two tests are joined by && in Picard, even for non-2-bit encodings.
                if bases != 2 && bases != qualities {
                    return Err(error(PICARD,format!(
                        "CBCL data not encoded in nibbles. (not currently supported) bitsPerBasecall : {bases} bitsPerQualityScore : {qualities}"
                    )).into());
                }
                let nbins = header.get_int()?;
                let mut bins =
                    Vec::with_capacity(array_size(nbins)?.min(header.remaining() as usize / 8));
                for _ in 0..nbins {
                    header.get_int()?;
                    bins.push(header.get_int()? as u8);
                }
                let mut offset = 0i64;
                let ntiles = header.get_int()?;
                let mut selected = None;
                for _ in 0..ntiles {
                    let tile = header.get_int()?;
                    let rows = header.get_int()?;
                    let size = header.get_int()?;
                    let compressed = header.get_int()?;
                    let info = Rc::new(TileData::new(tile, rows, size, compressed, offset));
                    let all = self.all_tiles.borrow();
                    let list=all.get(&(i as i32+1))?.and_then(Option::as_ref).ok_or_else(||null(concat!(
                        r#"Cannot invoke "java.util.List.add(Object)" because the return value "#,
                        r#"of "java.util.Map.get(Object)" is null"#)))?;
                    list.borrow_mut().push(info.clone());
                    if tile == tile_num {
                        selected = Some(info);
                    }
                    offset = offset.wrapping_add(i64::from(compressed));
                }
                let excluded = header.get()? == 1;
                if selected.is_none() {
                    continue;
                }
                self.cycles.borrow_mut()[i] = Some(Rc::new(CycleData::new(
                    version,
                    self.header_size,
                    bases,
                    qualities,
                    nbins,
                    Some(crate::picard::illumina::parser::read_data::SharedBytes::new(bins)),
                    ntiles,
                    selected,
                    excluded,
                )));
                self.base.streams[i] = Some(stream);
                self.base.streamFiles[i] = Some(file_path(file));
            }
        }
        Ok(())
    }

    fn cycle_at(&self, i: usize) -> JResult<Rc<CycleData>> {
        let cycles = self.cycles.borrow();
        cycles
            .get(i)
            .ok_or_else(|| bounds(i, cycles.len()))?
            .clone()
            .ok_or_else(missing_cycle)
    }

    fn readTileData(&mut self, tile_num: i32, locs: Option<&Locations>) -> ResultOf<()> {
        self.readHeader(tile_num)?;
        if self.cycle_at(0)?.tileInfo.is_none() {
            return Err(error(PICARD, format!("Could not find tile {tile_num}")).into());
        }
        let mut i = 0;
        let lengths = self.base.outputLengths.clone();
        for &len in lengths.borrow().iter() {
            for _ in 0..len {
                if self
                    .cached_tile
                    .as_ref()
                    .ok_or_else(no_cache)?
                    .get(i)
                    .ok_or_else(|| bounds(i, self.base.cycles as usize))?
                    .is_none()
                {
                    let cycle = self.cycle_at(i)?;
                    let tile = cycle.tileInfo.as_ref().ok_or_else(|| {
                        null(concat!(
                            r#"Cannot read field "tileNum" because "#,
                            r#""this.cycleData[totalCycleCount].tileInfo" is null"#
                        ))
                    })?;
                    if !self.filters.contains_key(&tile.tileNum) {
                        self.cacheFilterAndLocs(tile, locs)?;
                    }
                    self.cacheTile(i, tile, &cycle)?;
                }
                i += 1;
            }
        }
        self.tile_cached = true;
        self.close();
        Ok(())
    }

    fn sortCbcls(files: Option<&[Option<FileRef>]>) -> JResult<SurfaceFiles> {
        let files = files.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.List.iterator()" because "cbcls" is null"#)
        })?;
        let pattern = Pattern::compile(PATTERN)?;
        let mut sorted = SurfaceFiles::new();
        for file in files {
            let file = file.as_ref().ok_or_else(|| {
                null(concat!(
                    r#"Cannot invoke "java.io.File.getAbsolutePath()" "#,
                    r#"because "cbcl" is null"#
                ))
            })?;
            let path = path_text(file);
            let invalid = || {
                error(
                    PICARD,
                    format!("CBCL File {path} does not match expected pattern."),
                )
            };
            let matches = pattern.matches(&path)?.ok_or_else(invalid)?;
            let number = |i: usize| {
                matches
                    .get(i)
                    .and_then(Option::as_ref)
                    .and_then(|v| v.to_string().parse::<i32>().ok())
                    .ok_or_else(invalid)
            };
            let surface = number(3)?;
            let cycle = number(1)?;
            sorted
                .entry(surface)
                .or_default()
                .insert(cycle, file.clone());
        }
        Ok(sorted)
    }

    pub fn hasNext(&mut self) -> ResultOf<bool> {
        if self.queue.is_none() {
            self.advance()?;
        }
        Ok(self.queue.is_some())
    }

    // Java returns null at EOF and may throw even after a previous EOF.
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> ResultOf<Option<CbclData>> {
        if self.queue.is_none() {
            self.advance()?;
        }
        Ok(self.queue.take())
    }

    pub fn close(&mut self) {
        for stream in self.base.streams.iter_mut().flatten() {
            let _ = stream.close();
        }
    }

    fn advance(&mut self) -> ResultOf<()> {
        if !self.tile_cached {
            let locs = self.locs.clone();
            self.readTileData(self.tile_num, locs.as_ref())?;
        }
        let lengths = self.base.outputLengths.borrow();
        let first = self.cycle_at(0)?;
        let info = first.tileInfo.as_ref().ok_or_else(|| {
            null(concat!(
                r#"Cannot read field "tileNum" because "#,
                r#""this.cycleData[totalCycleCount].tileInfo" is null"#
            ))
        })?;
        let mut data = CbclData::new(Some(&lengths), info.tileNum)?;
        let mut i = 0;
        for (read, &len) in lengths.iter().enumerate() {
            for col in 0..len {
                let pos = *self
                    .cached_position
                    .get(i)
                    .ok_or_else(|| bounds(i, self.cached_position.len()))?;
                let bytes = self.cached_tile.as_ref().ok_or_else(no_cache)?[i]
                    .as_ref()
                    .ok_or_else(|| {
                        null(concat!(
                            r#"Cannot read the array length because "#,
                            r#""this.cachedTile[totalCycleCount]" is null"#
                        ))
                    })?;
                if pos >= bytes.len() {
                    return Ok(());
                }
                let cycle = self.cycle_at(i)?;
                let tile=cycle.getTileInfo().ok_or_else(||null(concat!(
                    r#"Cannot invoke "picard.illumina.parser.readers.BaseBclReader$TileData.getNumClustersInTile()" "#,
                    r#"because the return value of "picard.illumina.parser.readers.BaseBclReader$CycleData.getTileInfo()" is null"#)))?;
                if pos as i32 >= tile.getNumClustersInTile() {
                    return Ok(());
                }
                // Positions from earlier cycles stay advanced if this cycle fails.
                self.cached_position[i] += 1;
                self.base.decodeQualityBinnedBasecall(
                    Some(&data),
                    read as i32,
                    col,
                    i32::from(bytes[pos]),
                    Some(&cycle),
                )?;
                i += 1;
            }
        }
        let positions = self.positions.as_mut().ok_or_else(|| {
            null(concat!(
                r#"Cannot invoke "java.util.Iterator.next()" "#,
                r#"because "this.positionInfoIterator" is null"#
            ))
        })?;
        data.set_position_info(positions.next().ok_or_else(exhausted)?);
        self.queue = Some(data);
        Ok(())
    }

    fn cacheFilterAndLocs(&mut self, tile: &TileData, locs: Option<&Locations>) -> JResult<()> {
        let file = self
            .filter_files
            .borrow()
            .get(&tile.tileNum)
            .cloned()
            .flatten();
        let mut reader = FilterFileReader::try_new(file.as_deref().map(|v| v.as_path()))?;
        let locs = locs
            .ok_or_else(|| {
                null(r#"Cannot invoke "java.util.List.iterator()" because "locs" is null"#)
            })?
            .borrow();
        let mut values = Vec::new();
        while reader.has_next() {
            values.push(reader.next()?);
        }
        let mut positions = Vec::new();
        for (index, &passed) in values.iter().enumerate() {
            let position = locs.get(index).ok_or_else(exhausted)?;
            if passed {
                positions.push(position.clone());
            }
        }
        self.positions = Some(positions.into_iter());
        self.filters.insert(tile.tileNum, values);
        Ok(())
    }

    fn file_name(&self, i: usize) -> String {
        self.base.streamFiles[i]
            .as_deref()
            .map(path_text)
            .unwrap_or_default()
    }
    fn cycle_error(&self, i: usize, action: &str) -> JavaException {
        error(
            PICARD,
            format!(
                "Error while {action} for cycle {}. Offending file on disk is {}",
                i + 1,
                self.file_name(i)
            ),
        )
    }

    fn cacheTile(&mut self, i: usize, tile: &TileData, cycle: &CycleData) -> JResult<()> {
        let size = array_size(tile.compressedBlockSize)?;
        let mut read = || -> JResult<Option<Vec<u8>>> {
            let stream = self.base.streams[i].as_mut().ok_or_else(|| {
                null(r#"Cannot invoke "java.io.InputStream.skip(long)" because "stream" is null"#)
            })?;
            let mut left = tile.filePosition - stream.skip(tile.filePosition)?;
            while left > 0 {
                left -= stream.skip(left)?;
            }
            read_block(stream, size)
        };
        let block = read()
            .map_err(|e| {
                if e.class == "java.io.IOException" {
                    self.cycle_error(i, "reading from CBCL file")
                } else {
                    e
                }
            })?
            .ok_or_else(|| self.cycle_error(i, "reading from BCL file"))?;
        let bytes = self.decompressTile(i, tile, &block)?;
        let expanded = Self::promoteNibblesToBytes(&bytes)?;
        let filtered = self.filterNonPfReads(tile, cycle, expanded)?;
        self.cached_tile.as_mut().ok_or_else(no_cache)?[i] = Some(filtered);
        self.cached_position[i] = 0;
        Ok(())
    }

    fn filterNonPfReads(
        &self,
        tile: &TileData,
        cycle: &CycleData,
        bytes: Vec<u8>,
    ) -> JResult<Vec<u8>> {
        if cycle.pfExcluded {
            return Ok(bytes);
        }
        let values = &self.filters[&tile.tileNum];
        let mut out = Vec::with_capacity(values.iter().filter(|v| **v).count());
        for (i, &flag) in values.iter().enumerate() {
            let b = *bytes.get(i).ok_or_else(|| bounds(i, bytes.len()))?;
            if flag {
                out.push(b);
            }
        }
        Ok(out)
    }

    fn promoteNibblesToBytes(bytes: &[u8]) -> JResult<Vec<u8>> {
        let mut out = Vec::with_capacity(array_size((bytes.len() as i32).wrapping_mul(2))?);
        for b in bytes {
            out.push(b & 15);
            out.push(b >> 4);
        }
        Ok(out)
    }

    fn decompressTile(&self, i: usize, tile: &TileData, block: &[u8]) -> JResult<Vec<u8>> {
        let size = array_size(tile.uncompressedBlockSize)?;
        if size == 0 {
            return Ok(Vec::new());
        }
        let failure = |e: io::Error, n: usize| {
            if e.kind() == io::ErrorKind::UnexpectedEof {
                error(
                    PICARD,
                    format!(
                        "Unexpected end of file {} this file is likely corrupt or truncated. We have read {n} and were expecting to read {size}",
                        self.file_name(i)
                    ),
                )
            } else {
                self.cycle_error(i, "reading from CBCL file")
            }
        };
        // The input is a finite byte array. A larger inflater buffer could
        // never receive more than the entire block in a single refill.
        let mut gzip =
            GzipReader::new(block, size.min(block.len().max(1))).map_err(|e| failure(e, 0))?;
        // Do not force an extra read through the trailer after the announced
        // number of output bytes. The original requests zero bytes at that point.
        let mut out = Vec::new();
        let mut n = 0;
        while n < size {
            let end = size.min(n + 65536);
            out.resize(end, 0);
            let read = gzip.read(&mut out[n..]).map_err(|e| failure(e, n))?;
            if read == 0 {
                break;
            }
            n += read;
        }
        if n != size {
            return Err(self.cycle_error(i, "decompressing from BCL file"));
        }
        Ok(out)
    }

    pub fn getCycleData(&self) -> CycleArray {
        self.cycles.clone()
    }
    pub fn getHeaderSize(&self) -> i32 {
        self.header_size
    }
    pub fn getFilesForCycle(&self, i: i32) -> Vec<FileRef> {
        self.surfaces
            .values()
            .filter_map(|map| map.get(&i).cloned())
            .collect()
    }
    pub fn getAllTiles(&self) -> TileMap {
        self.all_tiles.clone()
    }
    pub fn clear(&mut self) {
        self.cached_tile = None;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::picard::illumina::parser::illumina_file_map::integer;
    use std::{path::PathBuf, sync::Arc};

    fn sample() -> CbclReader {
        let mut filters = IlluminaFileMap::new();
        filters.insert(integer(1101), None);
        CbclReader::new(
            Some(&[]),
            Some(Rc::new(RefCell::new(filters))),
            Some(Rc::new(RefCell::new(vec![1]))),
            1101,
            None,
            None,
        )
        .unwrap()
    }

    #[test]
    fn low_nibble_precedes_high_even_for_signed_bytes() {
        let input = (0u8..=255).collect::<Vec<_>>();
        let output = CbclReader::promoteNibblesToBytes(&input).unwrap();
        assert_eq!(output.len(), 512);
        for (&byte, &both) in input.iter().zip(output.as_chunks::<2>().0) {
            assert_eq!(both, [byte % 16, byte / 16]);
        }
    }

    #[test]
    fn last_file_wins_within_surface_and_cycle() {
        let names = [
            "C1.1/L001_2.cbcl",
            "C3.1/L001_1.cbcl",
            "C1.1/L001_1.cbcl",
            "C0001.1/L002_2Xcbcl",
        ];
        let files = names.map(|v| Some(Arc::new(PathBuf::from(v))));
        let mut reader = sample();
        reader.surfaces = CbclReader::sortCbcls(Some(&files)).unwrap();
        let selected = reader.getFilesForCycle(1);
        assert_eq!(selected.len(), 2);
        assert!(Arc::ptr_eq(&selected[0], files[2].as_ref().unwrap()));
        assert!(Arc::ptr_eq(&selected[1], files[3].as_ref().unwrap()));
        assert!(reader.getFilesForCycle(2).is_empty());
        assert_eq!(reader.getFilesForCycle(3).len(), 1);
    }

    #[test]
    fn filter_checks_input_length_even_on_rejected_rows() {
        let mut r = sample();
        let tile = TileData::new(1101, 4, 2, 0, 0);
        let mut c = CycleData::new(1, 6, 2, 2, 0, None, 1, None, false);
        r.filters.insert(1101, vec![true, false, true, false]);
        let b = vec![2, 4, 8, 9];
        assert_eq!(
            r.filterNonPfReads(&tile, &c, b.clone()).unwrap(),
            vec![2, 8]
        );
        let err = r.filterNonPfReads(&tile, &c, b[..3].to_vec()).unwrap_err();
        assert_eq!(err.class, "java.lang.ArrayIndexOutOfBoundsException");
        c.pfExcluded = true;
        assert_eq!(r.filterNonPfReads(&tile, &c, b.clone()).unwrap(), b);
    }

    #[test]
    fn exact_uncompressed_size_does_not_validate_the_trailer() {
        let r = sample();
        let mut tile = TileData::new(1101, 2, 1, 0, 0);
        // One stored DEFLATE block with one byte and no gzip trailer.
        let data = [31, 139, 8, 0, 0, 0, 0, 0, 2, 255, 1, 1, 0, 254, 255, 135];
        assert_eq!(r.decompressTile(0, &tile, &data).unwrap(), vec![135]);
        tile.uncompressedBlockSize = 2;
        let err = r.decompressTile(0, &tile, &data).unwrap_err();
        assert_eq!(err.class, PICARD);
        assert!(
            err.message
                .unwrap()
                .to_string()
                .contains("We have read 1 and were expecting to read 2")
        );
        tile.uncompressedBlockSize = 0;
        assert_eq!(r.decompressTile(0, &tile, &[]).unwrap(), Vec::<u8>::new());
    }

    #[test]
    fn cycle_and_tile_accessors_keep_aliases_after_clear() {
        let mut r = sample();
        let cycles = r.getCycleData();
        let all = r.getAllTiles();
        r.clear();
        assert!(Rc::ptr_eq(&cycles, &r.getCycleData()));
        assert!(Rc::ptr_eq(&all, &r.getAllTiles()));
        assert_eq!(all.borrow().size().unwrap(), 1);
        assert_eq!(cycles.borrow().len(), 1);
    }
}
