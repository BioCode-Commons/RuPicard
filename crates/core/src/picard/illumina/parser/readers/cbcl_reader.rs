//! Port of `picard/illumina/parser/readers/CbclReader.java` (owner: T33A).
#![allow(non_snake_case)]

use super::{
    super::{
        bcl_data::BclData,
        cbcl_data::CbclData,
        illumina_file_map::{FileRef, IlluminaFileMap},
        read_data::ReadData,
        read_structure::SharedInts,
    },
    abstract_illumina_position_file_reader::PositionInfo,
    base_bcl_reader::{BaseBclReader, BclInput, CycleData, TileData, io_exception, rethrown},
    filter_file_reader::FilterFileReader,
    m_map_backed_iterator_factory::ByteBuffer,
};
use crate::helpers::paths::absolute_path;
use crate::helpers::{
    exceptions::{self, Outcome, raised},
    lifecycle,
};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use ruhtsjdk::htsjdk::samtools::util::{Log, zip::ZlibInflate};
use rupicard_jdk::java::{
    io::streams::GzipInput, lang::throwable::ThrowableRef, util::regex::pattern::Pattern,
};
use std::{
    collections::BTreeMap,
    io::{self, Read},
    ops::Range,
    path::Path,
    sync::Arc,
};

/// The locations of a flow cell are the same for all of its tiles.
pub type Locations = Arc<[PositionInfo]>;
/// The tiles in the header of each cycle's file, by the number of the cycle.
pub type TileMap = BTreeMap<i32, Vec<TileData>>;
type SurfaceFiles = BTreeMap<i32, BTreeMap<i32, FileRef>>;
const PICARD: &str = "picard.PicardException";
const RUNTIME_IO: &str = "htsjdk.samtools.util.RuntimeIOException";
const INITIAL_HEADER_SIZE: i32 = 6;
const PATTERN: &str = r"^.+C(\d{1,4}).+L(\d{1,3})_(\d).cbcl$";

/// Clusters decoded in one go.
const BLOCK: usize = 128;

fn log() -> Log {
    lifecycle::log("CbclReader")
}
fn null(message: &str) -> ThrowableRef {
    exceptions::null(message).into()
}
fn bounds(i: usize, n: usize) -> ThrowableRef {
    exceptions::bounds(i as i32, n).into()
}
fn exhausted() -> ThrowableRef {
    exceptions::without_message("java.util.NoSuchElementException").into()
}
fn array_size(n: i32) -> Outcome<usize> {
    if n >= i32::MAX - 1 {
        return Err(raised(
            "java.lang.OutOfMemoryError",
            "Requested array size exceeds VM limit",
        ));
    }
    usize::try_from(n).map_err(|_| raised("java.lang.NegativeArraySizeException", n.to_string()))
}
fn path_text(path: &Path) -> String {
    absolute_path(path).display().to_string()
}
fn missing_cycle() -> ThrowableRef {
    null(r#"Cannot read field "tileInfo" because "this.cycleData[totalCycleCount]" is null"#)
}
fn read_block(stream: &mut BclInput, size: usize) -> Outcome<Option<Vec<u8>>> {
    // A regular CBCL input may advertise a much longer block than it has.
    // Bound the allocation by the remaining bytes and still do the short read.
    let available = stream.available()? as usize;
    let mut bytes = vec![0; size.min(available.saturating_add(1))];
    let n = stream.read(&mut bytes)?;
    Ok((n == size as i32).then_some(bytes))
}

pub struct CbclReader {
    pub base: BaseBclReader,
    /// The calls of every cycle without the clusters that failed the filter.
    cached_tile: Vec<Option<Vec<u8>>>,
    /// The next cluster to copy from the cache.
    cached_position: usize,
    tile_num: i32,
    tile_cached: bool,
    /// The next clusters, one row of all cycles each, and the rows still to return.
    calls: Vec<u8>,
    rows: Range<usize>,
    positions: Option<std::vec::IntoIter<PositionInfo>>,
    locs: Option<Locations>,
    cycles: Vec<Option<CycleData>>,
    filter_files: Arc<IlluminaFileMap>,
    filters: BTreeMap<i32, Vec<bool>>,
    surfaces: SurfaceFiles,
    header_size: i32,
    all_tiles: TileMap,
    output_cycles: SharedInts,
}

impl CbclReader {
    pub fn new(
        cbcls: &[FileRef],
        filter_files: Arc<IlluminaFileMap>,
        output_lengths: SharedInts,
        tile_num: i32,
        locs: Option<Locations>,
        output_cycles: SharedInts,
    ) -> Outcome<Self> {
        let base = BaseBclReader::withoutStrategy(Some(output_lengths))?;
        if !filter_files.contains_key(&tile_num) {
            return Err(raised(
                PICARD,
                format!("Filter file for tile {tile_num} does not exist."),
            ));
        }
        let surfaces = Self::sortCbcls(cbcls)?;
        let n = base.cycles as usize;
        Ok(Self {
            cached_tile: vec![None; n],
            cached_position: 0,
            tile_num,
            tile_cached: false,
            calls: vec![0; n * BLOCK],
            rows: 0..0,
            positions: None,
            locs,
            cycles: vec![None; n],
            filter_files,
            filters: BTreeMap::new(),
            surfaces,
            header_size: 0,
            all_tiles: (1..=base.cycles).map(|cycle| (cycle, Vec::new())).collect(),
            output_cycles,
            base,
        })
    }

    pub fn readHeader(&mut self, tile_num: i32) -> Outcome {
        log().info([format!("Processing tile {tile_num}")]);
        let result = (|| {
            for (surface, files) in &self.surfaces {
                for i in 0..self.base.cycles as usize {
                    let output = &self.output_cycles;
                    let cycle = *output.get(i).ok_or_else(|| bounds(i, output.len()))?;
                    let file=files.get(&cycle).ok_or_else(||raised(PICARD,format!(
                        "Expected cbcl file for surface {surface} cycle {} but it was not found.",i+1)))?;
                    let mut stream = self.base.open(Some(file), false, false, false)?;
                    let invalid =
                        || format!("BCL {} has invalid header structure.", path_text(file));
                    let mut prefix = [0u8; INITIAL_HEADER_SIZE as usize];
                    if stream.read(&mut prefix)? != INITIAL_HEADER_SIZE {
                        return Err(raised(RUNTIME_IO, invalid()));
                    }
                    let version = i16::from_le_bytes([prefix[0], prefix[1]]);
                    self.header_size = i32::from_le_bytes(prefix[2..].try_into().unwrap());
                    let cap = self.header_size.wrapping_sub(INITIAL_HEADER_SIZE);
                    if cap < 0 {
                        return Err(raised(
                            "java.lang.IllegalArgumentException",
                            format!("capacity < 0: ({cap} < 0)"),
                        ));
                    }
                    let raw = read_block(&mut stream, array_size(cap)?)?
                        .ok_or_else(|| raised(PICARD, invalid()))?;
                    let mut header = ByteBuffer::little_endian(raw);
                    let bases = header.get()?;
                    let qualities = header.get()?;
                    // The two tests are joined by && in Picard, even for non-2-bit encodings.
                    if bases != 2 && bases != qualities {
                        return Err(raised(
                            PICARD,
                            format!(
                                "CBCL data not encoded in nibbles. (not currently supported) bitsPerBasecall : {bases} bitsPerQualityScore : {qualities}"
                            ),
                        ));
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
                        let info = TileData::new(tile, rows, size, compressed, offset);
                        let list = self.all_tiles.entry(i as i32 + 1).or_default();
                        list.push(info.clone());
                        if tile == tile_num {
                            selected = Some(info);
                        }
                        offset = offset.wrapping_add(i64::from(compressed));
                    }
                    let excluded = header.get()? == 1;
                    if selected.is_none() {
                        continue;
                    }
                    self.cycles[i] = Some(CycleData::new(
                        version,
                        self.header_size,
                        bases,
                        qualities,
                        nbins,
                        bins,
                        ntiles,
                        selected,
                        excluded,
                    ));
                    self.base.streams[i] = Some(stream);
                    self.base.streamFiles[i] = Some(IOUtil::filePath(file.as_path()));
                }
            }
            Ok(())
        })();
        result.map_err(|e: ThrowableRef| {
            let text = e.to_string();
            rethrown(e, RUNTIME_IO, text)
        })
    }

    fn cycle_at(&self, i: usize) -> Outcome<&CycleData> {
        self.cycles
            .get(i)
            .ok_or_else(|| bounds(i, self.cycles.len()))?
            .as_ref()
            .ok_or_else(missing_cycle)
    }

    fn readTileData(&mut self, tile_num: i32) -> Outcome {
        self.readHeader(tile_num)?;
        for i in 0..self.cached_tile.len().max(1) {
            // readHeader stores a cycle only together with its tile.
            let cycle = self.cycle_at(i)?.clone();
            let tile = cycle.getTileInfo().ok_or_else(missing_cycle)?;
            if self.cached_tile[i].is_none() {
                if !self.filters.contains_key(&tile.tileNum) {
                    self.cacheFilterAndLocs(tile)?;
                }
                self.cacheTile(i, tile, &cycle)
                    .map_err(|e| rethrown(e, PICARD, self.failed(i, "reading from CBCL file")))?;
            }
        }
        self.tile_cached = true;
        self.close();
        Ok(())
    }

    fn sortCbcls(files: &[FileRef]) -> Outcome<SurfaceFiles> {
        let pattern = Pattern::compile(PATTERN)?;
        let mut sorted = SurfaceFiles::new();
        for file in files {
            let path = path_text(file);
            let invalid = || {
                raised(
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

    pub fn hasNext(&mut self) -> Outcome<bool> {
        if self.rows.is_empty() {
            self.advance()?;
        }
        Ok(!self.rows.is_empty())
    }

    /// None at the end of the tile.
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> Outcome<Option<CbclData>> {
        if !self.hasNext()? {
            return Ok(None);
        }
        let n = self.cycles.len();
        let row = self.rows.next().expect("hasNext checked the rows") * n;
        let mut calls = self.calls[row..row + n].iter().zip(&self.cycles);
        let mut reads = Vec::with_capacity(self.base.outputLengths.len());
        for &length in &*self.base.outputLengths {
            let mut bases = Vec::with_capacity(length as usize);
            let mut qualities = Vec::with_capacity(length as usize);
            for (&call, cycle) in calls.by_ref().take(length as usize) {
                let cycle = cycle.as_ref().ok_or_else(missing_cycle)?;
                let (base, quality) = BaseBclReader::decodeQualityBinnedBasecall(call, cycle)?;
                bases.push(base);
                qualities.push(quality);
            }
            let mut read = ReadData::new();
            read.set_bases(Some(bases));
            read.set_qualities(Some(qualities));
            reads.push(read);
        }
        let mut data = CbclData::new(BclData { reads }, self.tile_num);
        let positions = self.positions.as_mut().ok_or_else(|| {
            null(concat!(
                r#"Cannot invoke "java.util.Iterator.next()" "#,
                r#"because "this.positionInfoIterator" is null"#
            ))
        })?;
        data.set_position_info(Some(positions.next().ok_or_else(exhausted)?));
        Ok(Some(data))
    }

    pub fn close(&mut self) {
        for stream in self.base.streams.iter_mut().flatten() {
            let _ = stream.close();
        }
    }

    /// The calls of a cycle for the clusters that its tile has.
    fn column(&self, i: usize) -> Outcome<&[u8]> {
        let tile = self.cycle_at(i)?.getTileInfo().ok_or_else(missing_cycle)?;
        let clusters = tile.getNumClustersInTile().max(0) as usize;
        let calls = self.cached_tile[i].as_deref().unwrap_or_default();
        Ok(&calls[..calls.len().min(clusters)])
    }

    /// Copy the next clusters of the cached tile. Picard keeps a position per
    /// cycle and stops at the first cycle that has no call for a cluster.
    fn advance(&mut self) -> Outcome {
        if !self.tile_cached {
            self.readTileData(self.tile_num)?;
        }
        let start = self.cached_position;
        let mut end = start + BLOCK;
        for i in 0..self.cycles.len() {
            end = end.min(self.column(i)?.len());
        }
        let rows = end.saturating_sub(start);
        let n = self.cycles.len();
        if rows == 0 {
            // Picard decodes the calls of this cluster in the cycles before the first one without
            // a call. An unknown quality fails there. Another attempt takes the next cluster.
            for i in 0..n {
                let Some(&call) = self.column(i)?.get(start) else {
                    break;
                };
                BaseBclReader::decodeQualityBinnedBasecall(call, self.cycle_at(i)?)?;
            }
            self.cached_position += 1;
        }
        for (i, column) in self.cached_tile.iter().flatten().enumerate() {
            if rows != 0 {
                for (row, &call) in self.calls.chunks_exact_mut(n).zip(&column[start..end]) {
                    row[i] = call;
                }
            }
        }
        self.cached_position += rows;
        self.rows = 0..rows;
        Ok(())
    }

    fn cacheFilterAndLocs(&mut self, tile: &TileData) -> Outcome {
        let file = self.filter_files.get(&tile.tileNum).cloned().flatten();
        let mut reader = FilterFileReader::try_new(file.as_deref().map(|v| v.as_path()))?;
        let locs = self.locs.as_ref().ok_or_else(|| {
            null(r#"Cannot invoke "java.util.List.iterator()" because "locs" is null"#)
        })?;
        let mut values = Vec::new();
        while reader.has_next() {
            values.push(reader.next()?);
        }
        if locs.len() < values.len() {
            return Err(exhausted());
        }
        let passed = locs.iter().zip(&values).filter(|(_, passed)| **passed);
        let positions: Vec<_> = passed.map(|(position, _)| position.clone()).collect();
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
    fn failed(&self, i: usize, action: &str) -> String {
        let (cycle, file) = (i + 1, self.file_name(i));
        format!("Error while {action} for cycle {cycle}. Offending file on disk is {file}")
    }

    fn cacheTile(&mut self, i: usize, tile: &TileData, cycle: &CycleData) -> Outcome {
        let size = array_size(tile.compressedBlockSize)?;
        let mut read = || -> Outcome<Option<Vec<u8>>> {
            let stream = self.base.streams[i].as_mut().ok_or_else(|| {
                null(r#"Cannot invoke "java.io.InputStream.skip(long)" because "stream" is null"#)
            })?;
            let mut left = tile.filePosition - stream.skip(tile.filePosition)?;
            while left > 0 {
                left -= stream.skip(left)?;
            }
            read_block(stream, size)
        };
        let block =
            read()?.ok_or_else(|| raised(PICARD, self.failed(i, "reading from BCL file")))?;
        let bytes = self.decompressTile(i, tile, &block)?;
        let expanded = Self::promoteNibblesToBytes(&bytes)?;
        let filtered = self.filterNonPfReads(tile, cycle, expanded)?;
        self.cached_tile[i] = Some(filtered);
        Ok(())
    }

    fn filterNonPfReads(
        &self,
        tile: &TileData,
        cycle: &CycleData,
        bytes: Vec<u8>,
    ) -> Outcome<Vec<u8>> {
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

    fn promoteNibblesToBytes(bytes: &[u8]) -> Outcome<Vec<u8>> {
        let mut out = Vec::with_capacity(array_size((bytes.len() as i32).wrapping_mul(2))?);
        for b in bytes {
            out.push(b & 15);
            out.push(b >> 4);
        }
        Ok(out)
    }

    fn decompressTile(&self, i: usize, tile: &TileData, block: &[u8]) -> Outcome<Vec<u8>> {
        let size = array_size(tile.uncompressedBlockSize)?;
        if size == 0 {
            log().warn([format!(
                "Ignoring tile {} there are no PF reads.",
                tile.tileNum
            )]);
            return Ok(Vec::new());
        }
        let failure = |e: io::Error, n: usize| {
            if e.kind() == io::ErrorKind::UnexpectedEof {
                raised(
                    PICARD,
                    format!(
                        "Unexpected end of file {} this file is likely corrupt or truncated. We have read {n} and were expecting to read {size}",
                        self.file_name(i)
                    ),
                )
            } else {
                io_exception(e).into()
            }
        };
        // The input is a finite byte array. A larger inflater buffer could
        // never receive more than the entire block in a single refill.
        let mut gzip = GzipInput::new(block, size.min(block.len().max(1)), ZlibInflate::new())
            .map_err(|e| failure(e, 0))?;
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
            return Err(raised(
                PICARD,
                self.failed(i, "decompressing from BCL file"),
            ));
        }
        Ok(out)
    }

    pub fn getCycleData(&self) -> &[Option<CycleData>] {
        &self.cycles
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
    pub fn getAllTiles(&self) -> &TileMap {
        &self.all_tiles
    }
    pub fn clear(&mut self) {
        self.cached_tile.fill(None);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::picard::illumina::parser::illumina_file_map::integer;
    use std::path::PathBuf;

    fn sample() -> CbclReader {
        let mut filters = IlluminaFileMap::new();
        filters.insert(integer(1101), None);
        CbclReader::new(&[], filters.into(), [1].into(), 1101, None, [].into()).unwrap()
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
        let files = names.map(|v| Arc::new(PathBuf::from(v)));
        let mut reader = sample();
        reader.surfaces = CbclReader::sortCbcls(&files).unwrap();
        let selected = reader.getFilesForCycle(1);
        assert_eq!(selected.len(), 2);
        assert!(Arc::ptr_eq(&selected[0], &files[2]));
        assert!(Arc::ptr_eq(&selected[1], &files[3]));
        assert!(reader.getFilesForCycle(2).is_empty());
        assert_eq!(reader.getFilesForCycle(3).len(), 1);
    }

    #[test]
    fn filter_checks_input_length_even_on_rejected_rows() {
        let mut r = sample();
        let tile = TileData::new(1101, 4, 2, 0, 0);
        let mut c = CycleData::new(1, 6, 2, 2, 0, Vec::new(), 1, None, false);
        r.filters.insert(1101, vec![true, false, true, false]);
        let b = vec![2, 4, 8, 9];
        assert_eq!(
            r.filterNonPfReads(&tile, &c, b.clone()).unwrap(),
            vec![2, 8]
        );
        let err = r.filterNonPfReads(&tile, &c, b[..3].to_vec()).unwrap_err();
        assert_eq!(err.class(), "java.lang.ArrayIndexOutOfBoundsException");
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
        assert_eq!(err.class(), PICARD);
        assert!(
            err.getMessage()
                .unwrap()
                .to_string()
                .contains("We have read 1 and were expecting to read 2")
        );
        tile.uncompressedBlockSize = 0;
        assert_eq!(r.decompressTile(0, &tile, &[]).unwrap(), Vec::<u8>::new());
    }

    #[test]
    fn a_short_cycle_does_not_hide_an_unknown_quality_in_an_earlier_one() {
        let short = |first: &[u8], clusters: i32| {
            let mut filters = IlluminaFileMap::new();
            filters.insert(integer(7), None);
            let mut r =
                CbclReader::new(&[], filters.into(), [2].into(), 7, None, [].into()).unwrap();
            let cycle = |clusters| {
                let tile = TileData::new(7, clusters, 0, 0, 0);
                CycleData::new(1, 6, 2, 2, 1, vec![31], 1, Some(tile), true)
            };
            r.cycles = vec![Some(cycle(clusters)), Some(cycle(1))];
            r.cached_tile = vec![Some(first.to_vec()), Some(vec![1; 3])];
            r.tile_cached = true;
            let position = PositionInfo::new(1., 2., 1, 7).unwrap();
            r.positions = Some(vec![position; 3].into_iter());
            // The complete cluster comes first.
            assert!(r.next().unwrap().is_some());
            r
        };
        let unknown = |result: Outcome<bool>| {
            let message = result.unwrap_err().getMessage().unwrap().to_string();
            assert_eq!(message, "Index 3 out of bounds for length 1");
        };
        unknown(short(&[1, 12], 2).hasNext());
        // The tile of the first cycle ends before that call.
        assert!(!short(&[1, 12], 1).hasNext().unwrap());
        // The provider asks again before it goes on to the next tile.
        let mut r = short(&[1, 1, 12], 3);
        assert!(!r.hasNext().unwrap());
        unknown(r.hasNext());
    }

    #[test]
    fn the_shortest_cycle_ends_the_tile() {
        let mut filters = IlluminaFileMap::new();
        filters.insert(integer(7), None);
        let mut r =
            CbclReader::new(&[], filters.into(), [2, 1].into(), 7, None, [].into()).unwrap();
        let tile = TileData::new(7, 200, 0, 0, 0);
        let bins = vec![2, 12, 23, 37];
        let cycle = CycleData::new(1, 6, 2, 2, 4, bins, 1, Some(tile), true);
        r.cycles = vec![Some(cycle); 3];
        r.cached_tile = vec![
            Some(vec![0b0101; 180]),
            Some(vec![0; 150]),
            Some(vec![15; 300]),
        ];
        r.tile_cached = true;
        let position = PositionInfo::new(1., 2., 1, 7).unwrap();
        r.positions = Some(vec![position; 200].into_iter());
        for _ in 0..150 {
            assert!(r.hasNext().unwrap());
            let data = r.next().unwrap().unwrap();
            assert_eq!(data.get_tile(), 7);
        }
        assert!(!r.hasNext().unwrap());
        assert!(r.next().unwrap().is_none());
    }
}
