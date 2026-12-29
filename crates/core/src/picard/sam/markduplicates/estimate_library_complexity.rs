//! Port of `picard/sam/markduplicates/EstimateLibraryComplexity.java` (owner: T16).
#![allow(non_snake_case)]
use super::{
    elc_duplicates_finder::{Groups, bounds, null},
    elc_duplicates_finder_resolver::ElcDuplicatesFinderResolver,
    util::{
        abstract_mark_duplicates_command_line_program::AbstractMarkDuplicatesCommandLineProgram as Shared,
        abstract_optical_duplicate_finder_command_line_program::AbstractOpticalDuplicateFinderCommandLineProgram as Optical,
    },
};
use crate::helpers::exceptions::{error, picard_error, without_message};
use crate::{
    helpers::{
        exceptions, hts_records::AlignmentIo, jvm_heap::max_memory, lifecycle::log,
        progress::progress_logger, work_memory::RunLength,
    },
    picard::{
        cmdline::command_line_program::NativeResult,
        sam::{
            duplication_metrics_factory::DuplicationMetricsFactory,
            util::physical_location::PhysicalLocation,
        },
        util::graph_utils::map_order,
    },
};
use ruhtsjdk::htsjdk::samtools::{
    SAMReadGroupRecord, SAMRecord, SamReader,
    metrics::MetricsFile,
    util::{
        Histogram, IOUtil, SequenceUtil, SortingCollection, SortingCollectionCodec, SortingError,
        StringUtil, fast_hash::FastHashMap,
    },
};
use rupicard_jdk::java::lang::{
    math,
    throwable::{JResult, JavaException},
};
use std::{
    collections::HashMap,
    io::{self, Read, Write},
    path::PathBuf,
};

fn byte_at(a: Option<&[u8]>, i: i32) -> JResult<i8> {
    let a = a.ok_or_else(null)?;
    a.get(i as usize).map(|&b| b as i8).ok_or_else(|| {
        error(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!("Index {i} out of bounds for length {}", a.len()),
        )
    })
}

pub struct EstimateLibraryComplexity {
    pub inputs: Vec<String>,
    pub output: Option<String>,
    pub headers: MetricsFile<i32>,
    pub io: AlignmentIo,
    pub optical: Optical,
    pub tmp_dirs: Vec<PathBuf>,
    pub max_records_in_ram: i32,
    pub min_identical_bases: i32,
    pub max_diff_rate: f64,
    pub min_mean_quality: i32,
    pub max_group_ratio: i32,
    pub max_read_length: i32,
    pub min_group_count: i32,
    pub barcode_tag: Option<String>,
    pub read_one_barcode_tag: Option<String>,
    pub read_two_barcode_tag: Option<String>,
}
impl Default for EstimateLibraryComplexity {
    fn default() -> Self {
        Self::new()
    }
}
impl EstimateLibraryComplexity {
    pub fn new() -> Self {
        // The constructor runs before argument parsing, when the three tags are null.
        Self {
            inputs: vec![],
            output: None,
            headers: MetricsFile::new(),
            io: AlignmentIo::default(),
            optical: Optical::default(),
            tmp_dirs: vec![std::env::temp_dir()],
            max_records_in_ram: Self::constructor_limit(max_memory()),
            min_identical_bases: 5,
            max_diff_rate: 0.03,
            min_mean_quality: 20,
            max_group_ratio: 500,
            max_read_length: 0,
            min_group_count: 2,
            barcode_tag: None,
            read_one_barcode_tag: None,
            read_two_barcode_tag: None,
        }
    }
    fn constructor_limit(max_memory: i64) -> i32 {
        // The Java cast to int applies to the first quotient and can wrap.
        ((max_memory / i64::from(PairedReadSequence::getSizeInBytes())) as i32 / 2)
            .min(i32::MAX - 32)
    }
    pub fn customCommandLineValidation(&mut self) -> Option<Vec<String>> {
        let mut errors = Vec::new();
        if self.max_read_length > 0 && self.max_read_length < self.min_identical_bases {
            errors.push("MAX_READ_LENGTH must be greater than MIN_IDENTICAL_BASES".into());
        }
        if self.min_identical_bases <= 0 {
            errors.push("MIN_IDENTICAL_BASES must be greater than 0".into());
        }
        if errors.is_empty() {
            self.optical.customCommandLineValidation()
        } else {
            Some(errors)
        }
    }
    pub fn getBarcodeValue(&self, record: &SAMRecord) -> JResult<i32> {
        Self::getReadBarcodeValue(record, self.barcode_tag.as_deref())
    }
    fn getReadOneBarcodeValue(&self, record: &SAMRecord) -> JResult<i32> {
        Self::getReadBarcodeValue(record, self.read_one_barcode_tag.as_deref())
    }
    fn getReadTwoBarcodeValue(&self, record: &SAMRecord) -> JResult<i32> {
        Self::getReadBarcodeValue(record, self.read_two_barcode_tag.as_deref())
    }
    pub fn passesQualityCheck(
        &self,
        bases: &[u8],
        quals: Option<&[u8]>,
        prefix: i32,
        min_quality: i32,
    ) -> JResult<bool> {
        if (bases.len() as i32) < prefix {
            return Ok(false);
        }
        let prefix = usize::try_from(prefix).unwrap_or(0);
        if bases[..prefix].iter().any(|&b| SequenceUtil::isNoCall(b)) {
            return Ok(false);
        }
        let len = if self.max_read_length <= 0 {
            bases.len()
        } else {
            bases.len().min(self.max_read_length as usize)
        };
        let mut total = 0i32;
        if let Some(quals) = quals.and_then(|quals| quals.get(..len)) {
            for &q in quals {
                total = total.wrapping_add(i32::from(q as i8));
            }
        } else {
            for i in 0..len {
                total = total.wrapping_add(i32::from(byte_at(quals, i as i32)?));
            }
        }
        if len == 0 {
            return Err(error("java.lang.ArithmeticException", "/ by zero"));
        }
        Ok(total / len as i32 >= min_quality)
    }
}
/// The barcode variant has all three fields, even when one or more are zero.
/// The two hash arrays are absent until initHashes is called. All pairs of a sorting run are in
/// memory, but only those of one group have hashes: they are kept outside of the pair.
#[derive(Clone)]
pub struct PairedReadSequence {
    pub quality_ok: bool,
    pub bases: [Option<Vec<u8>>; 2],
    pub hashes: Option<Box<[Vec<i32>; 2]>>,
    pub barcodes: Option<[i32; 3]>,
    pub(super) end: ReadLocation,
}
#[allow(non_snake_case)]
impl PairedReadSequence {
    pub fn new(bases: [Option<Vec<u8>>; 2], barcodes: Option<[i32; 3]>) -> Self {
        Self {
            quality_ok: true,
            bases,
            hashes: None,
            barcodes,
            end: ReadLocation::new(),
        }
    }
    pub fn set_location(&mut self, rg: i16, tile: i16, x: i32, y: i32) {
        self.end.rg = rg;
        self.end.tile = tile;
        self.end.x = x;
        self.end.y = y;
    }
    pub(super) fn reads(&self) -> JResult<[&[u8]; 2]> {
        Ok([
            self.bases[0].as_deref().ok_or_else(null)?,
            self.bases[1].as_deref().ok_or_else(null)?,
        ])
    }
    /// The first `n` bases of a read, or None if it has less.
    fn first_bases(&self, side: usize, n: i32) -> Option<&[u8]> {
        self.bases[side].as_deref()?.get(..usize::try_from(n).ok()?)
    }
    /// The hashes of the first read, then those of the second; nothing before initHashes.
    pub(super) fn all_hashes(&self) -> impl DoubleEndedIterator<Item = &i32> {
        self.hashes.iter().flat_map(|both| both.iter().flatten())
    }
    pub fn initHashes(&mut self, n: i32, skip: i32, length: i32) -> JResult<()> {
        let [first, second] = &self.bases;
        let hashes = |read: &Option<Vec<u8>>| Self::getHashes(read.as_deref(), n, skip, length);
        self.hashes = Some(Box::new([hashes(first)?, hashes(second)?]));
        Ok(())
    }
    fn getHashes(read: Option<&[u8]>, n: i32, skip: i32, length: i32) -> JResult<Vec<i32>> {
        let size = usize::try_from(n)
            .map_err(|_| without_message("java.lang.NegativeArraySizeException"))?;
        if n == i32::MAX {
            return Err(without_message("java.lang.OutOfMemoryError"));
        }
        let mut hashes = Vec::new();
        hashes
            .try_reserve_exact(size)
            .map_err(|_| without_message("java.lang.OutOfMemoryError"))?;
        for k in 0..n {
            let mut hash = 1i32;
            let mut pos = skip.wrapping_add(k);
            while pos < length {
                let value = *read
                    .ok_or_else(null)?
                    .get(pos as usize)
                    .ok_or_else(bounds)?;
                hash = hash.wrapping_mul(31).wrapping_add(i32::from(value as i8));
                pos = pos.wrapping_add(n);
            }
            hashes.push(hash);
        }
        Ok(hashes)
    }
}

/// The location of a PairedReadSequence, which in Java extends
/// PhysicalLocationInt and adds the read group and the library.
#[derive(Clone, Copy, Debug)]
pub(super) struct ReadLocation {
    library: i16,
    rg: i16,
    tile: i16,
    x: i32,
    y: i32,
}
impl ReadLocation {
    fn new() -> Self {
        Self {
            library: 0,
            rg: -1,
            tile: -1,
            x: -1,
            y: -1,
        }
    }
}
#[allow(non_snake_case)]
impl PhysicalLocation for ReadLocation {
    fn getReadGroup(&self) -> JResult<i16> {
        Ok(self.rg)
    }
    fn setReadGroup(&mut self, rg: i16) -> JResult<()> {
        self.rg = rg;
        Ok(())
    }
    fn getLibraryId(&self) -> JResult<i16> {
        Ok(self.library)
    }
    fn setLibraryId(&mut self, lib: i16) -> JResult<()> {
        self.library = lib;
        Ok(())
    }
    fn getX(&self) -> i32 {
        self.x
    }
    fn setX(&mut self, x: i32) {
        self.x = x
    }
    fn getY(&self) -> i32 {
        self.y
    }
    fn setY(&mut self, y: i32) {
        self.y = y
    }
    fn getTile(&self) -> i16 {
        self.tile
    }
    fn setTile(&mut self, tile: i16) {
        self.tile = tile
    }
}

impl PairedReadSequence {
    const NUMBER_BASES_IN_READ: i32 = 150;
    pub const fn getSizeInBytes() -> i32 {
        16 + 4
            + (2 * 4)
            + 1
            + 2 * (24 + 8 + Self::NUMBER_BASES_IN_READ)
            + 2
            + (2 * (24 + 8))
            + 8
            + 4
    }
    pub fn getReadGroup(&self) -> i16 {
        self.end.rg
    }
    pub fn setReadGroup(&mut self, id: i16) {
        self.end.rg = id
    }
    pub fn getLibraryId(&self) -> i16 {
        self.end.library
    }
    pub fn setLibraryId(&mut self, id: i16) {
        self.end.library = id
    }
    pub fn getCodec<'a>() -> PairedReadCodec<'a> {
        PairedReadCodec::default()
    }
}

pub struct PairedReadSequenceWithBarcodes(pub PairedReadSequence);
impl Default for PairedReadSequenceWithBarcodes {
    fn default() -> Self {
        Self::new()
    }
}
impl PairedReadSequenceWithBarcodes {
    pub fn new() -> Self {
        Self(PairedReadSequence::new([None, None], Some([0; 3])))
    }
    pub fn from_read(val: Option<&PairedReadSequence>) -> JResult<Self> {
        let v = val.ok_or_else(|| picard_error("val was null"))?;
        let mut copy = Self::new();
        let p = &mut copy.0;
        p.set_location(v.getReadGroup(), v.end.tile, v.end.x, v.end.y);
        p.quality_ok = v.quality_ok;
        for (i, read) in v.bases.iter().enumerate() {
            p.bases[i] = Some(
                read.as_ref()
                    .ok_or_else(|| {
                        exceptions::null(format!(
                            "Cannot invoke \"[B.clone()\" because \"val.read{}\" is null",
                            i + 1
                        ))
                    })?
                    .clone(),
            );
        }
        p.setLibraryId(v.getLibraryId());
        Ok(copy)
    }
    pub const fn getSizeInBytes() -> i32 {
        PairedReadSequence::getSizeInBytes() + 12
    }
}

pub struct PairedReadComparator {
    pub bases: i32,
}
impl PairedReadComparator {
    // Equivalence: EQP-ELC-KEYS
    /// A number for each pair that compares like `compare`. None if the pair has none.
    fn key(&self, pair: &PairedReadSequence) -> Option<u64> {
        let mut key = 0;
        for side in 0..2 {
            for &base in pair.first_bases(side, self.bases)? {
                key = if self.bases <= 5 {
                    // Bytes from 64 to 127 are in the same order without their two highest bits.
                    (key << 6) | u64::from(base.checked_sub(64).filter(|&low| low < 64)?)
                } else if self.bases <= 16 {
                    (key << 2) | b"ACGT".iter().position(|&b| b == base)? as u64
                } else {
                    return None;
                };
            }
        }
        Some(key)
    }

    pub fn compare(&self, lhs: &PairedReadSequence, rhs: &PairedReadSequence) -> JResult<i32> {
        for side in 0..2 {
            let ends = [lhs, rhs].map(|pair| pair.first_bases(side, self.bases));
            if let [Some(a), Some(b)] = ends {
                if let Some((&a, &b)) = a.iter().zip(b).find(|(a, b)| a != b) {
                    return Ok(i32::from(a as i8) - i32::from(b as i8));
                }
                continue;
            }
            for i in 0..self.bases {
                let delta = i32::from(byte_at(lhs.bases[side].as_deref(), i)?)
                    - i32::from(byte_at(rhs.bases[side].as_deref(), i)?);
                if delta != 0 {
                    return Ok(delta);
                }
            }
        }
        Ok(0)
    }
}
// Java byte-array streams return -1 at EOF even for a zero-length read.
// Rust Read returns 0 for both an empty destination and EOF. Peek once
// and retain the byte for the next length, barcode or record.
struct PairInput<'a> {
    source: &'a mut dyn Read,
    saved: Option<u8>,
}
impl PairInput<'_> {
    fn at_end(&mut self) -> io::Result<bool> {
        if self.saved.is_some() {
            return Ok(false);
        }
        let mut next = [0u8];
        if self.source.read(&mut next)? == 0 {
            return Ok(true);
        }
        self.saved = Some(next[0]);
        Ok(false)
    }
}
impl Read for PairInput<'_> {
    fn read(&mut self, dst: &mut [u8]) -> io::Result<usize> {
        if dst.is_empty() {
            return Ok(0);
        }
        if let Some(byte) = self.saved.take() {
            dst[0] = byte;
            return Ok(1);
        }
        self.source.read(dst)
    }
}
#[derive(Default)]
pub struct PairedReadCodec<'a> {
    input: Option<PairInput<'a>>,
    output: Option<&'a mut dyn Write>,
}
impl Clone for PairedReadCodec<'_> {
    fn clone(&self) -> Self {
        Self::default()
    }
}
fn write_error(_: io::Error) -> JavaException {
    picard_error("Error write out read pair.")
}
fn read_error(_: io::Error) -> JavaException {
    picard_error("Exception reading read pair.")
}
fn next_bytes<const N: usize>(input: &mut dyn Read) -> JResult<[u8; N]> {
    let mut data = [0; N];
    input.read_exact(&mut data).map_err(read_error)?;
    Ok(data)
}
impl<'a> PairedReadCodec<'a> {
    pub fn setOutputStream(&mut self, stream: &'a mut dyn Write) {
        self.output = Some(stream)
    }
    pub fn setInputStream(&mut self, stream: &'a mut dyn Read) {
        self.input = Some(PairInput {
            source: stream,
            saved: None,
        })
    }
    pub fn encode(&mut self, val: &PairedReadSequence) -> JResult<()> {
        let out = self.output.as_mut().ok_or_else(null)?;
        out.write_all(&val.getReadGroup().to_be_bytes())
            .map_err(write_error)?;
        out.write_all(&val.end.tile.to_be_bytes())
            .map_err(write_error)?;
        out.write_all(&val.end.x.to_be_bytes())
            .map_err(write_error)?;
        out.write_all(&val.end.y.to_be_bytes())
            .map_err(write_error)?;
        for (index, read) in val.bases.iter().enumerate() {
            let bases = read.as_ref().ok_or_else(|| {
                exceptions::null(format!(
                    "Cannot read the array length because \"val.read{}\" is null",
                    index + 1
                ))
            })?;
            out.write_all(&(bases.len() as i32).to_be_bytes())
                .map_err(write_error)?;
            out.write_all(bases).map_err(write_error)?;
        }
        Ok(())
    }
    pub fn decode(&mut self) -> JResult<Option<PairedReadSequence>> {
        let input = self.input.as_mut().ok_or_else(null)?;
        // Read group, tile, x and y. The stream may end before the read group.
        let mut head = [0; 12];
        let mut length = 0;
        while length < head.len() {
            match input.read(&mut head[length..]) {
                Ok(0) if length < 2 => return Ok(None),
                Ok(0) => return Err(read_error(io::ErrorKind::UnexpectedEof.into())),
                Ok(n) => length += n,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                Err(e) => return Err(read_error(e)),
            }
        }
        let mut head = head.as_slice();
        let group = i16::from_be_bytes(next_bytes(&mut head)?);
        let tile = i16::from_be_bytes(next_bytes(&mut head)?);
        let x = i32::from_be_bytes(next_bytes(&mut head)?);
        let y = i32::from_be_bytes(next_bytes(&mut head)?);
        let mut p = PairedReadSequence::new([None, None], None);
        p.set_location(group, tile, x, y);
        for read in &mut p.bases {
            let size = i32::from_be_bytes(next_bytes(input)?);
            if size < 0 {
                return Err(error(
                    "java.lang.NegativeArraySizeException",
                    size.to_string(),
                ));
            }
            if size >= i32::MAX - 1 {
                return Err(without_message("java.lang.OutOfMemoryError"));
            }
            let mut b = vec![0; size as usize];
            // DataInputStream.read(byte[]) performs exactly one read, unlike readFully.
            if size == 0 && input.at_end().map_err(read_error)?
                || input.read(&mut b).map_err(read_error)? != b.len()
            {
                return Err(picard_error(format!(
                    "Could not read {size} bytes from temporary file."
                )));
            }
            *read = Some(b)
        }
        Ok(Some(p))
    }
}
#[derive(Default)]
pub struct PairedReadWithBarcodesCodec<'a>(pub PairedReadCodec<'a>);
impl Clone for PairedReadWithBarcodesCodec<'_> {
    fn clone(&self) -> Self {
        Self::default()
    }
}
impl PairedReadWithBarcodesCodec<'_> {
    pub fn encode(&mut self, val: &PairedReadSequence) -> JResult<()> {
        let bars = val
            .barcodes
            .ok_or_else(|| picard_error("Val was not a PairedReadSequenceWithBarcodes"))?;
        self.0.encode(val)?;
        let output = self.0.output.as_mut().ok_or_else(null)?;
        for barcode in bars {
            output
                .write_all(&barcode.to_be_bytes())
                .map_err(write_error)?;
        }
        Ok(())
    }
    pub fn decode(&mut self) -> JResult<Option<PairedReadSequence>> {
        let Some(v) = self.0.decode()? else {
            return Ok(None);
        };
        let mut p = PairedReadSequenceWithBarcodes::from_read(Some(&v))?.0;
        let input = self.0.input.as_mut().ok_or_else(null)?;
        let mut barcodes = [0; 3];
        for b in &mut barcodes {
            *b = i32::from_be_bytes(next_bytes(input)?)
        }
        p.barcodes = Some(barcodes);
        Ok(Some(p))
    }
}
#[derive(Clone)]
struct PairCodec(bool);
impl SortingCollectionCodec<PairedReadSequence> for PairCodec {
    fn encode(&mut self, pair: &PairedReadSequence, stream: &mut dyn Write) -> io::Result<()> {
        let mut codec = PairedReadSequence::getCodec();
        codec.setOutputStream(stream);
        if self.0 {
            PairedReadWithBarcodesCodec(codec).encode(pair)
        } else {
            codec.encode(pair)
        }
        .map_err(io::Error::other)
    }
    fn decode(&mut self, stream: &mut dyn Read) -> io::Result<Option<PairedReadSequence>> {
        let mut codec = PairedReadSequence::getCodec();
        codec.setInputStream(stream);
        if self.0 {
            PairedReadWithBarcodesCodec(codec).decode()
        } else {
            codec.decode()
        }
        .map_err(io::Error::other)
    }
}
#[allow(non_snake_case)]
impl EstimateLibraryComplexity {
    pub fn getReadBarcodeValue(
        record: &ruhtsjdk::htsjdk::samtools::SAMRecord,
        tag: Option<&str>,
    ) -> JResult<i32> {
        let Some(tag) = tag else { return Ok(0) };
        let value = record.getStringAttribute(tag).map_err(|e| {
            let error: ruhtsjdk::htsjdk::samtools::SAMRecordError = e.into();
            rupicard_jdk::java::lang::throwable::JavaException {
                class: error.className(),
                message: error.getMessageOrNull().map(Into::into),
            }
        })?;
        Ok(value.map_or(0, |s| {
            rupicard_jdk::java::lang::j_str::JStr::from(s).hashCode()
        }))
    }
}
// Preserve the insertion history for the Java String key iteration order.
// The lookup table is never itself traversed.
#[derive(Default)]
struct Libraries {
    names: Vec<String>,
    data: HashMap<String, Groups>,
}
impl EstimateLibraryComplexity {
    pub fn getNextGroup<I>(
        &self,
        iter: &mut std::iter::Peekable<I>,
    ) -> NativeResult<Vec<PairedReadSequence>>
    where
        I: Iterator<Item = Result<PairedReadSequence, SortingError>>,
    {
        let first = iter
            .next()
            .ok_or_else(|| without_message("java.util.NoSuchElementException"))??;
        let mut group = vec![first];
        'outer: while let Some(next) = iter.peek() {
            match next {
                Err(_) => return Err(Box::new(iter.next().expect("peeked").err().expect("error"))),
                Ok(next) => {
                    let ends = [0, 1].map(|side| {
                        let first = group[0].first_bases(side, self.min_identical_bases)?;
                        Some(first == next.first_bases(side, self.min_identical_bases)?)
                    });
                    match ends {
                        [Some(true), Some(true)] => {
                            group.push(iter.next().expect("peeked")?);
                            continue;
                        }
                        [Some(_), Some(_)] => break,
                        _ => {}
                    }
                    for i in 0..self.min_identical_bases {
                        for side in 0..2 {
                            if byte_at(group[0].bases[side].as_deref(), i)?
                                != byte_at(next.bases[side].as_deref(), i)?
                            {
                                break 'outer;
                            }
                        }
                    }
                }
            }
            group.push(iter.next().expect("peeked")?);
        }
        Ok(group)
    }
    pub fn splitByLibrary(
        &self,
        group: &[PairedReadSequence],
        headers: &[SAMReadGroupRecord],
    ) -> JResult<Vec<(String, Vec<usize>)>> {
        let mut names: Vec<&str> = Vec::new();
        let mut indices: Vec<Vec<usize>> = Vec::new();
        // The place of the library of each read group in the two lists.
        let mut places: FastHashMap<i16, usize> = FastHashMap::default();
        for (i, p) in group.iter().enumerate() {
            let id = p.getReadGroup();
            if let Some(&place) = places.get(&id) {
                indices[place].push(i);
                continue;
            }
            let lib = if id == -1 {
                "Unknown"
            } else {
                headers
                    .get(id as usize)
                    .ok_or_else(|| {
                        error(
                            "java.lang.IndexOutOfBoundsException",
                            format!("Index {id} out of bounds for length {}", headers.len()),
                        )
                    })?
                    .getLibrary()
                    .unwrap_or("Unknown")
            };
            let place = names.iter().position(|&name| name == lib);
            let place = place.unwrap_or_else(|| {
                names.push(lib);
                indices.push(Vec::new());
                names.len() - 1
            });
            places.insert(id, place);
            indices[place].push(i);
        }
        Ok(map_order(&names)
            .into_iter()
            .map(|p| (names[p].to_owned(), std::mem::take(&mut indices[p])))
            .collect())
    }
    // Equivalence: EQP-SORT-USERS, EQP-ELC-KEYS
    pub fn doWork(&mut self) -> NativeResult<i32> {
        for input in &self.inputs {
            IOUtil::assertFileIsReadable(input)?;
        }
        const CLASS: &str = "EstimateLibraryComplexity";
        let log = log(CLASS);
        let limit = self.io.max_records.map(|_| self.max_records_in_ram);
        log.info([
            "Will store ",
            &limit.map_or("null".into(), |limit| limit.to_string()),
            " read pairs in memory before sorting.",
        ]);
        let mut groups = Vec::new();
        let use_barcodes = self.barcode_tag.is_some()
            || self.read_one_barcode_tag.is_some()
            || self.read_two_barcode_tag.is_some();
        if self.io.max_records.is_none() {
            return Err(Box::new(exceptions::null(
                r#"Cannot invoke "java.lang.Integer.intValue()" because "this.MAX_RECORDS_IN_RAM" is null"#,
            )));
        }
        if self.tmp_dirs.is_empty() {
            self.tmp_dirs.push(std::env::temp_dir());
        }
        let comparator = PairedReadComparator {
            bases: self.min_identical_bases,
        };
        // A number that the user gives is kept. The default is printed in the
        // metrics header, but the sorter need not always hold that many pairs.
        // The order of pairs with the same first bases decides about the groups.
        let limit = self.max_records_in_ram;
        let mut length = if limit == Self::constructor_limit(max_memory()) {
            RunLength::for_ties(Self::constructor_limit)
        } else {
            RunLength::with_length(limit, limit)
        };
        let mut sorter = SortingCollection::newInstanceFromPaths(
            PairCodec(use_barcodes),
            |a, b| {
                comparator
                    .compare(a, b)
                    .expect("accepted pairs contain both complete seeds")
            },
            limit,
            &self.tmp_dirs,
        )?;
        let bases = comparator.bases;
        sorter.sort_runs_by_key(move |pair| PairedReadComparator { bases }.key(pair));
        sorter.encode_in_pool(move |pair, bytes| {
            PairCodec(use_barcodes).encode(pair, bytes).map(|()| true)
        });
        let mut progress = progress_logger(CLASS, 1_000_000, "Read", "records");
        for file in &self.inputs {
            let mut pending: FastHashMap<String, PairedReadSequence> = FastHashMap::default();
            let mut reader = self.io.reader(file)?;
            let header = reader.getSharedFileHeader().ok_or_else(null)?;
            let own_groups = header.getReadGroups();
            groups.extend_from_slice(own_groups);
            // The place in `groups` of each read group of this file, once it was looked for.
            let mut places: Vec<Option<i16>> = vec![None; own_groups.len()];
            for row in reader.iterator()? {
                let rec = row?;
                if !rec.getReadPairedFlag() {
                    continue;
                }
                let first = rec.getFirstOfPairFlag()?;
                if (!first && !rec.getSecondOfPairFlag()?) || rec.isSecondaryOrSupplementary() {
                    continue;
                }
                let name = rec.tryGetReadName()?.ok_or_else(|| {
                    exceptions::null(
                        r#"Cannot invoke "String.equals(Object)" because "readName" is null"#,
                    )
                })?;
                let old = pending.remove(name);
                let fresh = old.is_none();
                let mut pair = match old {
                    Some(pair) => pair,
                    None => {
                        let mut p =
                            PairedReadSequence::new([None, None], use_barcodes.then_some([0; 3]));
                        let finder = self
                            .optical
                            .opticalDuplicateFinder
                            .as_mut()
                            .ok_or_else(null)?;
                        if finder.parser.addLocationInformation(name, &mut p.end)?
                            && let Some(rg) = rec.getReadGroup()?
                        {
                            let find =
                                || groups.iter().position(|g| g == rg).map_or(-1, |i| i as i16);
                            let own = own_groups.iter().position(|g| std::ptr::eq(g, rg));
                            p.setReadGroup(match own {
                                Some(own) => *places[own].get_or_insert_with(find),
                                None => find(),
                            });
                        }
                        p
                    }
                };
                let mut bases = rec.tryGetReadBases()?.unwrap_or_default().to_vec();
                let valid = self.passesQualityCheck(
                    &bases,
                    Some(rec.tryGetBaseQualities()?.unwrap_or_default()),
                    self.min_identical_bases,
                    self.min_mean_quality,
                )?;
                pair.quality_ok &= valid;
                if rec.getReadNegativeStrandFlag() {
                    SequenceUtil::reverseComplementInPlace(&mut bases);
                }
                pair.bases[usize::from(!first)] = Some(bases);
                if let Some(bars) = &mut pair.barcodes {
                    if first {
                        bars[0] = self.getBarcodeValue(&rec)?;
                        bars[1] = self.getReadOneBarcodeValue(&rec)?;
                    } else {
                        bars[2] = self.getReadTwoBarcodeValue(&rec)?
                    }
                }
                if fresh {
                    pending.insert(name.to_owned(), pair);
                } else if pair.bases.iter().all(Option::is_some) && pair.quality_ok {
                    length.add(&mut sorter, pair)?
                }
                progress.record(&rec)?;
            }
            reader.close()?;
        }
        let count = progress.getCount();
        log.info([format!(
            "Finished reading - read {count} records - moving on to scanning for duplicates."
        )]);
        let mut it = sorter.iterator()?.peekable();
        let mut libraries = Libraries::default();
        let power = math::pow(4.0, f64::from(self.min_identical_bases.wrapping_mul(2))) as i32;
        if power == 0 {
            return Err(Box::new(error(
                "java.lang.ArithmeticException",
                "/ by zero",
            )));
        }
        let mean = ((count / 2) / i64::from(power)).max(1) as i32;
        let mut processed = 0i32;
        let mut last = std::time::Instant::now();
        let mut resolver = ElcDuplicatesFinderResolver::new(
            self.max_diff_rate,
            self.max_read_length,
            self.min_identical_bases,
            use_barcodes,
            self.optical.opticalDuplicateFinder.as_ref(),
        );
        while it.peek().is_some() {
            let mut group = self.getNextGroup(&mut it)?;
            if group.len() as i32 > mean.wrapping_mul(self.max_group_ratio) {
                let prefix = |i: usize| {
                    let bases = group[0].bases[i].as_deref().unwrap_or_default();
                    StringUtil::bytesToString(&bases[..self.min_identical_bases as usize])
                };
                log.warn([format!(
                    "Omitting group with over {} times the expected mean number of read pairs. Mean={mean}, Actual={}. Prefixes: {} / {}",
                    self.max_group_ratio,
                    group.len(),
                    prefix(0),
                    prefix(1)
                )]);
                continue;
            }
            for (name, slots) in self.splitByLibrary(&group, &groups)? {
                let hist = libraries.data.entry(name.clone()).or_insert_with(|| {
                    libraries.names.push(name.clone());
                    Groups {
                        duplication: Histogram::withLabels("duplication_group_count", &name),
                        optical: Histogram::withLabels(
                            "duplication_group_count",
                            "optical_duplicates",
                        ),
                    }
                });
                let mut slots: Vec<_> = slots.into_iter().map(Some).collect();
                resolver.resolveAndSearch(&mut group, &mut slots, hist)?;
            }
            processed = processed.wrapping_add(1);
            if last.elapsed().as_millis() > 60_000 {
                log.info([format!("Processed {processed} groups.")]);
                last = std::time::Instant::now();
            }
        }
        drop(it);
        sorter.cleanup();
        let mut file = MetricsFile::new();
        for h in self.headers.getHeaders() {
            file.addHeader(h.clone());
        }
        for i in map_order(&libraries.names) {
            let name = &libraries.names[i];
            let hist = libraries.data.remove(name).expect("known library");
            let (histogram, examined, duplicate, optical) = hist.summarize(self.min_group_count);
            let mut m = DuplicationMetricsFactory::createMetrics();
            let v = m.base_mut();
            v.library = Some(name.clone());
            v.read_pairs_examined = examined;
            v.read_pair_duplicates = duplicate;
            v.read_pair_optical_duplicates = optical;
            m.calculateDerivedFields()?;
            file.addMetric(Shared::bean(&m));
            file.addHistogram(histogram);
        }
        let output = self.output.as_deref().ok_or_else(null)?;
        file.writeFile(output)
            .map_err(|e| exceptions::metrics_file(output, e))?;
        Ok(0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn command_defaults_follow_the_pre_parse_constructor() {
        let mut cmd = EstimateLibraryComplexity::new();
        let limit = cmd.max_records_in_ram;
        assert_eq!(
            limit,
            EstimateLibraryComplexity::constructor_limit(max_memory())
        );
        cmd.barcode_tag = Some("BC".into());
        assert_eq!(cmd.max_records_in_ram, limit);
        // Written by Picard with -Xmx1g, -Xmx3g and -Xmx1g -XX:+UseSerialGC.
        for (heap, expected) in [
            (1 << 30, 1139853),
            (3 << 30, 3419559),
            (1037959168, 1101867),
        ] {
            assert_eq!(EstimateLibraryComplexity::constructor_limit(heap), expected);
        }
        assert_eq!(
            (
                PairedReadSequence::getSizeInBytes(),
                PairedReadSequenceWithBarcodes::getSizeInBytes()
            ),
            (471, 483)
        );
        cmd.min_identical_bases = 0;
        assert_eq!(
            cmd.customCommandLineValidation().unwrap(),
            ["MIN_IDENTICAL_BASES must be greater than 0"]
        );
        assert!(cmd.optical.opticalDuplicateFinder.is_none());
        cmd.min_identical_bases = 5;
        assert!(cmd.customCommandLineValidation().is_none());
        assert!(cmd.optical.opticalDuplicateFinder.is_some());
    }
    #[test]
    fn seed_rejection_precedes_quality_lookup_and_quality_is_signed() {
        let mut cmd = EstimateLibraryComplexity::new();
        assert!(!cmd.passesQualityCheck(b"AN", None, 2, 20).unwrap());
        assert!(!cmd.passesQualityCheck(b"A", None, 2, 20).unwrap());
        assert!(
            !cmd.passesQualityCheck(b"AC", Some(&[40, 255]), 1, 20)
                .unwrap()
        );
        cmd.max_read_length = 1;
        assert!(cmd.passesQualityCheck(b"AC", Some(&[20]), 1, 20).unwrap());
        assert_eq!(
            cmd.passesQualityCheck(b"AC", Some(&[]), 1, 20)
                .unwrap_err()
                .class,
            "java.lang.ArrayIndexOutOfBoundsException"
        );
    }
    #[test]
    fn spill_codec_preserves_only_the_fields_present_in_the_stream() {
        let mut pair = PairedReadSequence::new(
            [Some(b"AGTC".to_vec()), Some(vec![255, 3])],
            Some([1, -8, i32::MIN]),
        );
        pair.set_location(-41, 313, i32::MAX, i32::MIN);
        pair.setLibraryId(8);
        pair.quality_ok = false;
        let mut out = Vec::new();
        let mut codec = PairCodec(true);
        codec.encode(&pair, &mut out).unwrap();
        let mut reader = out.as_slice();
        let copy = codec.decode(&mut reader).unwrap().unwrap();
        assert_eq!(copy.bases, pair.bases);
        assert_eq!(copy.barcodes, pair.barcodes);
        assert_eq!(
            (copy.getReadGroup(), copy.end.tile, copy.end.x, copy.end.y),
            (-41, 313, i32::MAX, i32::MIN)
        );
        assert_eq!(copy.getLibraryId(), 0);
        assert!(copy.quality_ok);
        assert!(codec.decode(&mut reader).unwrap().is_none());
        assert!(codec.decode(&mut &out[..1]).unwrap().is_none());
        assert!(codec.decode(&mut &out[..2]).is_err());
    }
    #[test]
    fn keys_compare_like_the_comparator() {
        // Every pair of bytes in each of the places, and few letters in all of them.
        let mut random = 5_u32;
        let mut letter = |letters: &[u8]| {
            random = random.wrapping_mul(1_103_515_245).wrapping_add(12345);
            letters[(random >> 16) as usize % letters.len()]
        };
        for bases in [1, 5, 6, 16, 17] {
            let comparator = PairedReadComparator { bases };
            let mut pairs = Vec::new();
            for letters in [&b"ACGT"[..], b"ACGTN@az\x7f", b"AC=\x80\xff"] {
                for _ in 0..60 {
                    let mut read = |n| Some((0..n).map(|_| letter(letters)).collect::<Vec<_>>());
                    let mut reads = [read(bases + 1), read(bases)];
                    if pairs.len() % 2 == 1 {
                        let PairedReadSequence { bases, .. } = &pairs[pairs.len() - 1];
                        reads[0].clone_from(&bases[0]);
                    }
                    pairs.push(PairedReadSequence::new(reads, None));
                }
            }
            for byte in 0..=255 {
                let mut read = vec![b'C'; bases as usize];
                read[bases as usize / 2] = byte;
                pairs.push(PairedReadSequence::new(
                    [Some(read.clone()), Some(read)],
                    None,
                ));
            }
            let mut keyed = 0;
            for a in &pairs {
                for b in &pairs {
                    let sign = (0..2 * bases as usize)
                        .map(|i| {
                            let at = |pair: &PairedReadSequence| {
                                let side = i / bases as usize;
                                let read = pair.bases[side].as_ref().unwrap();
                                read[i % bases as usize] as i8
                            };
                            at(a).cmp(&at(b))
                        })
                        .find(|order| order.is_ne())
                        .unwrap_or(std::cmp::Ordering::Equal);
                    assert_eq!(comparator.compare(a, b).unwrap().cmp(&0), sign);
                    if let (Some(x), Some(y)) = (comparator.key(a), comparator.key(b)) {
                        assert_eq!(x.cmp(&y), sign);
                        keyed += 1;
                    }
                }
            }
            assert_eq!(keyed > 3000, bases < 17, "{bases}: {keyed}");
        }
        let short = PairedReadSequence::new([Some(b"ACGT".to_vec()), None], None);
        assert_eq!(PairedReadComparator { bases: 3 }.key(&short), None);
        assert_eq!(PairedReadComparator { bases: 5 }.key(&short), None);
    }

    #[test]
    fn signed_comparison_and_early_exit() {
        let a = PairedReadSequence::new([Some(vec![254]), None], None);
        let b = PairedReadSequence::new([Some(vec![127]), None], None);
        assert_eq!(
            PairedReadComparator { bases: 3 }.compare(&a, &b).unwrap(),
            -129
        );
    }

    #[test]
    fn zero_length_at_eof_is_an_error_but_a_following_record_remains_readable() {
        let empty = PairedReadSequence::new([Some(vec![]), Some(vec![])], None);
        let full = PairedReadSequence::new([Some(vec![3]), Some(vec![4])], None);
        let mut bytes = Vec::new();
        let mut codec = PairCodec(false);
        codec.encode(&empty, &mut bytes).unwrap();
        assert!(codec.decode(&mut bytes.as_slice()).is_err());
        codec.encode(&full, &mut bytes).unwrap();
        let mut stream = bytes.as_slice();
        let mut input = PairedReadCodec::default();
        input.setInputStream(&mut stream);
        assert_eq!(input.decode().unwrap().unwrap().bases, empty.bases);
        assert_eq!(input.decode().unwrap().unwrap().bases, full.bases);
        assert!(input.decode().unwrap().is_none());
    }
}
