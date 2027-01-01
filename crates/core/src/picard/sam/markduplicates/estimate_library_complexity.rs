//! Port of `picard/sam/markduplicates/EstimateLibraryComplexity.java` (owner: T16).
#![allow(non_snake_case)]
use super::{
    elc_duplicates_finder::{Groups, bounds, failure, null},
    elc_duplicates_finder_resolver::ElcDuplicatesFinderResolver,
    util::{
        abstract_mark_duplicates_command_line_program::AbstractMarkDuplicatesCommandLineProgram as Shared,
        abstract_optical_duplicate_finder_command_line_program::AbstractOpticalDuplicateFinderCommandLineProgram as Optical,
        read_ends_for_mark_duplicates::End,
    },
};
use crate::{
    helpers::hts_records::AlignmentIo,
    picard::{
        cmdline::command_line_program::NativeResult,
        sam::duplication_metrics_factory::DuplicationMetricsFactory, util::graph_utils::map_order,
    },
};
use ruhtsjdk::htsjdk::samtools::{
    SAMReadGroupRecord, SAMRecord, SamReader,
    metrics::MetricsFile,
    util::{
        Histogram, IOUtil, SequenceUtil, SortingCollection, SortingCollectionCodec, SortingError,
    },
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    collections::HashMap,
    io::{self, Read, Write},
    path::PathBuf,
};

fn exception(class: &'static str, message: impl Into<String>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into().into()),
    }
}
fn picard(message: impl Into<String>) -> JavaException {
    exception("picard.PicardException", message)
}
fn npe(message: &str) -> JavaException {
    exception("java.lang.NullPointerException", message)
}
fn byte_at(a: Option<&[u8]>, i: i32) -> JResult<i8> {
    let a = a.ok_or_else(null)?;
    a.get(i as usize).map(|&b| b as i8).ok_or_else(|| {
        exception(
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
        let bytes = PairedReadSequence::getSizeInBytes();
        Self {
            inputs: vec![],
            output: None,
            headers: MetricsFile::new(),
            io: AlignmentIo::default(),
            optical: Optical::default(),
            tmp_dirs: vec![std::env::temp_dir()],
            max_records_in_ram: ((1 << 30) / bytes / 2).min(i32::MAX - 32),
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
        for i in 0..prefix {
            if SequenceUtil::isNoCall(bases[i as usize]) {
                return Ok(false);
            }
        }
        let len = if self.max_read_length <= 0 {
            bases.len()
        } else {
            bases.len().min(self.max_read_length as usize)
        };
        if len == 0 {
            return Err(exception("java.lang.ArithmeticException", "/ by zero"));
        }
        // A complete prefix needs only one bounds check. Use Java signed
        // bytes and wrapping int arithmetic even for long quality arrays.
        let total = if let Some(q) = quals.and_then(|q| q.get(..len))
            && len <= i32::MAX as usize
        {
            q.iter()
                .fold(0i32, |sum, &b| sum.wrapping_add(i32::from(b as i8)))
        } else {
            let mut sum = 0i32;
            for i in 0..len {
                sum = sum.wrapping_add(i32::from(byte_at(quals, i as i32)?));
            }
            sum
        };
        Ok(total / len as i32 >= min_quality)
    }
}
/// The barcode variant has all three fields, even when one or more are zero.
/// The two hash arrays are absent until initHashes is called.
#[derive(Clone)]
pub struct PairedReadSequence {
    pub quality_ok: bool,
    pub bases: [Option<Vec<u8>>; 2],
    pub hashes: [Option<Vec<i32>>; 2],
    pub barcodes: Option<[i32; 3]>,
    pub(super) end: End,
}
#[allow(non_snake_case)]
impl PairedReadSequence {
    pub fn new(bases: [Option<Vec<u8>>; 2], barcodes: Option<[i32; 3]>) -> Self {
        Self {
            quality_ok: true,
            bases,
            hashes: [None, None],
            barcodes,
            end: location(),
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
    pub fn initHashes(&mut self, n: i32, skip: i32, length: i32) -> JResult<()> {
        for (hashes, read) in self.hashes.iter_mut().zip(&self.bases) {
            *hashes = Some(Self::getHashes(read.as_deref(), n, skip, length)?);
        }
        Ok(())
    }
    fn getHashes(read: Option<&[u8]>, n: i32, skip: i32, length: i32) -> JResult<Vec<i32>> {
        let size =
            usize::try_from(n).map_err(|_| failure("java.lang.NegativeArraySizeException"))?;
        if n == i32::MAX {
            return Err(failure("java.lang.OutOfMemoryError"));
        }
        let mut hashes = Vec::new();
        hashes
            .try_reserve_exact(size)
            .map_err(|_| failure("java.lang.OutOfMemoryError"))?;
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

fn location() -> End {
    End {
        library: 0,
        barcode: [0; 3],
        first: (-1, -1),
        orientation: 0,
        second: (-1, -1),
        tile: -1,
        x: -1,
        y: -1,
        index: 0,
        mate_index: -1,
        rg: -1,
        optical_orientation: 0,
        score: 0,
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
        let v = val.ok_or_else(|| picard("val was null"))?;
        let mut copy = Self::new();
        let p = &mut copy.0;
        p.set_location(v.getReadGroup(), v.end.tile, v.end.x, v.end.y);
        p.quality_ok = v.quality_ok;
        for (i, read) in v.bases.iter().enumerate() {
            p.bases[i] = Some(
                read.as_ref()
                    .ok_or_else(|| {
                        npe(&format!(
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
    #[inline]
    fn five_base_prefix(read: Option<&[u8]>) -> Option<u64> {
        let &[a, b, c, d, e] = read?.first_chunk::<5>()?;
        Some(u64::from_le_bytes([a, b, c, d, e, 0, 0, 0]))
    }

    pub fn compare(&self, lhs: &PairedReadSequence, rhs: &PairedReadSequence) -> JResult<i32> {
        for side in 0..2 {
            // A complete default prefix fits in one word. Extract the first
            // unequal byte, retaining the exact signed difference from Java.
            // Short or missing reads require the original early return order.
            if self.bases == 5
                && let Some(a) = Self::five_base_prefix(lhs.bases[side].as_deref())
                && let Some(b) = Self::five_base_prefix(rhs.bases[side].as_deref())
            {
                if a != b {
                    let shift = (a ^ b).trailing_zeros() & !7;
                    return Ok(i32::from((a >> shift) as i8) - i32::from((b >> shift) as i8));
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
    picard("Error write out read pair.")
}
fn read_error(_: io::Error) -> JavaException {
    picard("Exception reading read pair.")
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
                npe(&format!(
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
        let mut group = [0; 2];
        if let Err(e) = input.read_exact(&mut group) {
            if e.kind() == io::ErrorKind::UnexpectedEof {
                return Ok(None);
            }
            return Err(read_error(e));
        }
        let mut p = PairedReadSequence::new([None, None], None);
        let tile = i16::from_be_bytes(next_bytes(input)?);
        let x = i32::from_be_bytes(next_bytes(input)?);
        let y = i32::from_be_bytes(next_bytes(input)?);
        p.set_location(i16::from_be_bytes(group), tile, x, y);
        for read in &mut p.bases {
            let size = i32::from_be_bytes(next_bytes(input)?);
            if size < 0 {
                return Err(exception(
                    "java.lang.NegativeArraySizeException",
                    size.to_string(),
                ));
            }
            if size >= i32::MAX - 1 {
                return Err(failure("java.lang.OutOfMemoryError"));
            }
            let mut b = vec![0; size as usize];
            // DataInputStream.read(byte[]) performs exactly one read, unlike readFully.
            if size == 0 && input.at_end().map_err(read_error)?
                || input.read(&mut b).map_err(read_error)? != b.len()
            {
                return Err(picard(format!(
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
            .ok_or_else(|| picard("Val was not a PairedReadSequenceWithBarcodes"))?;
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
            .ok_or_else(|| failure("java.util.NoSuchElementException"))??;
        let mut group = vec![first];
        'outer: while let Some(next) = iter.peek() {
            match next {
                Err(_) => return Err(Box::new(iter.next().expect("peeked").err().expect("error"))),
                Ok(next) => {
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
        let mut names = Vec::new();
        let mut indices: HashMap<&str, Vec<usize>> = HashMap::new();
        for (i, p) in group.iter().enumerate() {
            let id = p.getReadGroup();
            let lib = if id == -1 {
                "Unknown"
            } else {
                headers
                    .get(id as usize)
                    .ok_or_else(|| {
                        exception(
                            "java.lang.IndexOutOfBoundsException",
                            format!("Index {id} out of bounds for length {}", headers.len()),
                        )
                    })?
                    .getLibrary()
                    .unwrap_or("Unknown")
            };
            indices
                .entry(lib)
                .or_insert_with(|| {
                    names.push(lib);
                    Vec::new()
                })
                .push(i);
        }
        Ok(map_order(&names)
            .into_iter()
            .map(|p| {
                (
                    names[p].to_owned(),
                    indices.remove(names[p]).expect("known library"),
                )
            })
            .collect())
    }
    pub fn doWork(&mut self) -> NativeResult<i32> {
        self.execute().map_err(|e| {
            super::simple_mark_duplicates_with_mate_cigar::with_exception_class(
                e,
                self.io.reference.as_deref(),
            )
        })
    }
    fn execute(&mut self) -> NativeResult<i32> {
        for input in &self.inputs {
            IOUtil::assertFileIsReadable(input)?;
        }
        let mut groups = Vec::new();
        let use_barcodes = self.barcode_tag.is_some()
            || self.read_one_barcode_tag.is_some()
            || self.read_two_barcode_tag.is_some();
        if self.io.max_records.is_none() {
            return Err(Box::new(npe(
                r#"Cannot invoke "java.lang.Integer.intValue()" because "this.MAX_RECORDS_IN_RAM" is null"#,
            )));
        }
        if self.tmp_dirs.is_empty() {
            self.tmp_dirs.push(std::env::temp_dir());
        }
        let comparator = PairedReadComparator {
            bases: self.min_identical_bases,
        };
        let mut sorter = SortingCollection::newInstanceFromPaths(
            PairCodec(use_barcodes),
            |a, b| {
                comparator
                    .compare(a, b)
                    .expect("accepted pairs contain both complete seeds")
            },
            self.max_records_in_ram,
            &self.tmp_dirs,
        )?;
        let mut count = 0i64;
        for file in &self.inputs {
            let mut pending: HashMap<String, PairedReadSequence> = HashMap::new();
            let mut reader = self.io.reader(file)?;
            // This reader is private and consumed once. Keep validation and
            // pairing in order, including errors from the next record.
            if matches!(self.io.policy.as_str(), "STRICT" | "SILENT")
                && self.io.reference.is_none()
                && file.ends_with(".bam")
                && !file.contains("://")
                && std::fs::metadata(file).is_ok_and(|m| m.is_file() && m.len() >= 8 * 1024 * 1024)
            {
                let workers = std::thread::available_parallelism()
                    .map_or(0, |n| n.get().saturating_sub(1).min(2));
                reader.prepare_ordered_bam_scan(workers);
            }
            let header = reader.getSharedFileHeader().ok_or_else(null)?;
            groups.extend_from_slice(header.getReadGroups());
            for row in reader.iterator()? {
                let rec = row?;
                if !rec.getReadPairedFlag() {
                    continue;
                }
                let first = rec.getFirstOfPairFlag()?;
                if (!first && !rec.getSecondOfPairFlag()?) || rec.isSecondaryOrSupplementary() {
                    continue;
                }
                let name = rec.getReadName().ok_or_else(|| {
                    npe(r#"Cannot invoke "String.equals(Object)" because "readName" is null"#)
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
                            p.setReadGroup(
                                groups.iter().position(|g| g == rg).map_or(-1, |i| i as i16),
                            );
                        }
                        p
                    }
                };
                let mut bases = rec.getReadBases().unwrap_or_default().to_vec();
                let valid = self.passesQualityCheck(
                    &bases,
                    Some(rec.getBaseQualities().unwrap_or_default()),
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
                    sorter.add(pair)?
                }
                count = count.wrapping_add(1);
            }
            reader.close()?;
        }
        let mut it = sorter.iterator()?.peekable();
        let mut libraries = Libraries::default();
        let power = 4f64.powi(self.min_identical_bases.wrapping_mul(2)) as i32;
        if power == 0 {
            return Err(Box::new(exception(
                "java.lang.ArithmeticException",
                "/ by zero",
            )));
        }
        let mean = ((count / 2) / i64::from(power)).max(1) as i32;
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
        file.writeFile(self.output.as_deref().ok_or_else(null)?)?;
        Ok(0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn command_defaults_follow_the_pre_parse_constructor() {
        let mut cmd = EstimateLibraryComplexity::new();
        assert_eq!(cmd.max_records_in_ram, 1139853);
        cmd.barcode_tag = Some("BC".into());
        assert_eq!(cmd.max_records_in_ram, 1139853);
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
