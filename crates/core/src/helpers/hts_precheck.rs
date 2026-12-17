//! Bounded, header-only checks for the launcher's child. Never give an
//! untrusted length to a general BAM reader. Validate each complete BGZF
//! member with RuHTSJDK, then check the binary dictionary against the text.

use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMTextHeaderCodec, SortOrder, ValidationStringency,
    util::{BlockGunzipper, BufferedLineReader, IOUtil},
};
use std::collections::HashSet;
use std::io::{BufRead, BufReader, Read};

const RAW: usize = 1 << 20;
const DECODED: usize = 1 << 20;
const BLOCKS: usize = 64;
const LINE: usize = 65536;
const GROUPS: usize = 1024;

/// Private exit protocol. Neither plain success (no answer) nor a signal
/// is affirmative. Distinguish the two orders for openInputs' first reader.
pub const HOLDS: u8 = 42;
pub const COORDINATE: u8 = 43;
pub const QUERYNAME: u8 = 44;

#[derive(Clone, Copy)]
#[repr(u8)]
pub enum Miss {
    Invalid = 50,
    Raw,
    Decoded,
    Blocks,
    Line,
    Groups,
    Library,
    Collision,
    Order,
    VcfMagic,
    VcfBlock,
    VcfEnd,
}

use Miss::*;
type Result<T> = std::result::Result<T, Miss>;

pub fn reason(code: u8) -> &'static str {
    [
        (Invalid, "invalid or incomplete SAM/BAM header"),
        (Raw, "input byte limit"),
        (Decoded, "decoded byte limit"),
        (Blocks, "BGZF block limit"),
        (Line, "header line limit"),
        (Groups, "read group limit"),
        (Library, "expected one distinct named library"),
        (Collision, "ambiguous library filename"),
        (Order, "merge order is not supported by this header"),
        (VcfMagic, "expected VCF magic"),
        (VcfBlock, "invalid initial BGZF member"),
        (VcfEnd, "missing or misplaced BGZF terminator"),
    ]
    .into_iter()
    .find(|(m, _)| *m as u8 == code)
    .map_or("missing or invalid helper answer", |(_, why)| why)
}

fn text(bytes: &[u8]) -> Result<SAMFileHeader> {
    if !bytes.ends_with(b"\n") || !bytes.is_ascii() {
        return Err(Invalid);
    }
    let header = std::str::from_utf8(bytes).map_err(|_| Invalid)?;
    let mut groups = 0;
    let mut ids = HashSet::new();
    for (index, line) in header.lines().enumerate() {
        if line.len() > LINE {
            return Err(Line);
        }
        if !line.bytes().all(|b| b == b'\t' || (32..=126).contains(&b)) {
            return Err(Invalid);
        }
        let mut fields = line.split('\t');
        let kind = fields.next().ok_or(Invalid)?;
        match kind {
            "@CO" if line.starts_with("@CO\t") => continue,
            "@HD" if index == 0 => (),
            "@SQ" | "@PG" => (),
            "@RG" => {
                groups += 1;
                if groups > GROUPS {
                    return Err(Groups);
                }
            }
            _ => return Err(Invalid),
        }
        let mut tags = HashSet::new();
        for field in fields {
            let (tag, value) = field.split_once(':').ok_or(Invalid)?;
            if tag.len() != 2
                || !tag.as_bytes()[0].is_ascii_alphabetic()
                || !tag.as_bytes()[1].is_ascii_alphanumeric()
                || value.is_empty()
                || !tags.insert(tag)
                || (tag == "ID" && !ids.insert((kind, value)))
            {
                return Err(Invalid);
            }
        }
    }
    let mut codec = SAMTextHeaderCodec::new();
    codec
        .setValidationStringency(ValidationStringency::STRICT)
        .map_err(|_| Invalid)?;
    let mut lines = BufferedLineReader::fromString(header);
    let h = codec.decode(&mut lines, None).map_err(|_| Invalid)?;
    if h.getReadGroups().len() != groups {
        return Err(Invalid);
    }
    Ok(h)
}

// Stop at a definite first record or EOF after a complete line. The
// outer Take bounds physical reads, including the BufReader's read-ahead.
fn sam(mut reader: impl BufRead) -> Result<SAMFileHeader> {
    let mut bytes = Vec::new();
    loop {
        if bytes.len() == RAW {
            return Err(Raw);
        }
        match reader.fill_buf().map_err(|_| Invalid)?.first() {
            Some(b'@') => (),
            Some(b'!'..=b'~') | None => return text(&bytes),
            _ => return Err(Invalid),
        }
        let size = reader
            .by_ref()
            .take((LINE + 3) as u64)
            .read_until(b'\n', &mut bytes)
            .map_err(|_| Invalid)?;
        if size > LINE + 2 {
            return Err(Line);
        }
        if !bytes.ends_with(b"\n") {
            return Err(if bytes.len() == RAW { Raw } else { Invalid });
        }
    }
}

struct Bam<R> {
    source: R,
    inflater: BlockGunzipper,
    block: Vec<u8>,
    data: Vec<u8>,
    offset: usize,
    raw: usize,
    blocks: usize,
}

impl<R: Read> Bam<R> {
    fn more(&mut self) -> Result<()> {
        if self.blocks >= BLOCKS {
            return Err(Blocks);
        }
        self.blocks += 1;
        if self.raw + 18 > RAW {
            return Err(Raw);
        }
        let block = &mut self.block;
        self.source
            .read_exact(&mut block[..18])
            .map_err(|_| Invalid)?;
        let size = usize::from(u16::from_le_bytes([block[16], block[17]])) + 1;
        if block[12..16] != *b"BC\x02\x00" || size < 28 {
            return Err(Invalid);
        }
        self.raw += size;
        if self.raw > RAW {
            return Err(Raw);
        }
        self.source
            .read_exact(&mut block[18..size])
            .map_err(|_| Invalid)?;
        let n = u32::from_le_bytes(block[size - 4..size].try_into().map_err(|_| Invalid)?) as usize;
        if !(1..=65536).contains(&n) {
            return Err(Invalid);
        }
        let start = self.data.len();
        if start + n > DECODED {
            return Err(Decoded);
        }
        self.data.resize(start + n, 0);
        self.inflater
            .unzipBlock(&mut self.data[start..], &block[..size], size)
            .map_err(|_| Invalid)?;
        Ok(())
    }

    fn bytes(&mut self, n: usize) -> Result<&[u8]> {
        let start = self.offset;
        self.offset = start
            .checked_add(n)
            .filter(|&end| end <= DECODED)
            .ok_or(Decoded)?;
        while self.data.len() < self.offset {
            self.more()?;
        }
        Ok(&self.data[start..self.offset])
    }

    fn int(&mut self) -> Result<usize> {
        i32::from_le_bytes(self.bytes(4)?.try_into().map_err(|_| Invalid)?)
            .try_into()
            .map_err(|_| Invalid)
    }

    fn header(mut self) -> Result<SAMFileHeader> {
        self.inflater.setCheckCrcs(true);
        if self.bytes(4)? != b"BAM\x01" {
            return Err(Invalid);
        }
        let len = self.int()?;
        let header = text(self.bytes(len)?)?;
        let sequences = header.getSequenceDictionary().getSequences();
        if self.int()? != sequences.len() {
            return Err(Invalid);
        }
        for seq in sequences {
            let name = seq.getSequenceName().ok_or(Invalid)?;
            let len = self.int()?;
            if len != name.len() + 1
                || self.bytes(len)?.strip_suffix(&[0]) != Some(name.as_bytes())
                || self.int()? != seq.getSequenceLength() as usize
            {
                return Err(Invalid);
            }
        }
        Ok(header)
    }
}

fn read_header(input: impl Read, require_bam: bool) -> Result<SAMFileHeader> {
    let mut reader = BufReader::new(input.take(RAW as u64));
    match reader.fill_buf().map_err(|_| Invalid)?.first() {
        Some(b'@') if !require_bam => sam(reader),
        Some(0x1f) => Bam {
            source: reader,
            inflater: BlockGunzipper::new(),
            block: vec![0; 65536],
            data: Vec::new(),
            offset: 0,
            raw: 0,
            blocks: 0,
        }
        .header(),
        _ => Err(Invalid),
    }
}

/// A block-copy index refers to numeric sequence IDs. Require the same
/// ordered names and lengths, including in a replacement header. The child
/// sends only a digest to its parent.
pub fn index_dictionary(input: impl Read, require_bam: bool) -> Result<Vec<u8>> {
    let header = read_header(input, require_bam)?;
    if header.getSortOrder() != SortOrder::coordinate {
        return Err(Order);
    }
    let mut data = Vec::new();
    for seq in header.getSequenceDictionary().getSequences() {
        let name = seq.getSequenceName().ok_or(Invalid)?.as_bytes();
        data.extend_from_slice(&(name.len() as u32).to_le_bytes());
        data.extend_from_slice(name);
        data.extend_from_slice(&seq.getSequenceLength().to_le_bytes());
    }
    Ok(data)
}

/// The request already reflects Picard's arguments and defaults. An
/// assumption overrides SO, but never turns an unreadable header into a hit.
pub fn inspect(input: impl Read + Seek, request: &str) -> Result<u8> {
    if matches!(request, "vcf" | "vcf-bgzf") {
        return vcf(input, request == "vcf-bgzf");
    }
    let header = read_header(input, false)?;
    if request == "one-library" {
        let mut names = header.getReadGroups().iter().filter_map(|g| g.getLibrary());
        let name = names.next().ok_or(Library)?;
        if names.any(|other| other != name) {
            return Err(Library);
        }
        let safe = IOUtil::makeFileNameSafe(name);
        if safe.is_empty() || safe.eq_ignore_ascii_case("unknown") || safe.len() > 247 {
            return Err(Collision);
        }
        return Ok(HOLDS);
    }
    match (request, header.getSortOrder()) {
        ("assumed", _)
        | ("coordinate", SortOrder::coordinate)
        | ("queryname", SortOrder::queryname) => Ok(HOLDS),
        ("first", SortOrder::coordinate) => Ok(COORDINATE),
        ("first", SortOrder::queryname) => Ok(QUERYNAME),
        _ => Err(Order),
    }
}

use ruhtsjdk::htsjdk::samtools::util::{
    BlockCompressedStreamConstants as Bgzf, GzipCodec, zip::LibdeflateInflater,
};
use std::io::{self, Seek, SeekFrom};

/// Shared with GatherVcfs when it strips a later header. Only inflate
/// complete members. Never allocate according to an unchecked ISIZE.
pub(super) struct VcfBlocks {
    gunzip: GzipCodec,
    prefix: LibdeflateInflater,
    member: Vec<u8>,
    decoded: Vec<u8>,
}

impl VcfBlocks {
    pub(super) fn new() -> Self {
        Self {
            gunzip: GzipCodec::new(),
            prefix: LibdeflateInflater::new(true),
            member: vec![0; Bgzf::MAX_COMPRESSED_BLOCK_SIZE],
            decoded: vec![],
        }
    }

    pub(super) fn decoded(&self) -> &[u8] {
        &self.decoded
    }

    fn frame(&mut self, file: &mut impl Read) -> io::Result<usize> {
        let h = Bgzf::BLOCK_HEADER_LENGTH;
        file.read_exact(&mut self.member[..h])?;
        let size = 1 + usize::from(u16::from_le_bytes([self.member[16], self.member[17]]));
        if self.member[..4] != Bgzf::GZIP_BLOCK_PREAMBLE[..4]
            || self.member[10..16] != Bgzf::GZIP_BLOCK_PREAMBLE[10..16]
            || size < 28
        {
            return Err(io::Error::other("not a BGZF member"));
        }
        file.read_exact(&mut self.member[h..size])?;
        let block = &self.member[..size];
        if block == Bgzf::EMPTY_GZIP_BLOCK {
            return Ok(0);
        }
        let n = u32::from_le_bytes(block[size - 4..].try_into().unwrap()) as usize;
        if !(1..=65536).contains(&n) {
            return Err(io::Error::other("invalid uncompressed BGZF size"));
        }
        self.decoded.resize(n, 0);
        Ok(size)
    }

    // flate2 collapses multiple distinct failures to "corrupt deflate
    // stream". Only on that failure, check which member first fails in
    // the damaged local file. RFC 1951 §3.2.3 reserves BTYPE=11. Do not
    // label a different bit error, a short member or a bad CRC that way.
    pub(super) fn reserved_block_type(file: &mut impl Read) -> io::Result<bool> {
        let mut blocks = Self::new();
        blocks.gunzip.setCheckCrcs(true);
        loop {
            let size = blocks.frame(file)?;
            if size == 0 {
                return Ok(false);
            }
            if blocks.member[Bgzf::BLOCK_HEADER_LENGTH] & 6 == 6 {
                return Ok(true);
            }
            blocks
                .gunzip
                .decompressInto(&blocks.member[..size], &mut blocks.decoded)?;
        }
    }

    // The Tabix data reader, unlike precheck, ignores CRCs and accepts
    // unused deflate payload bytes. Both must check the actual ISIZE.
    pub(super) fn tabix(&mut self, file: &mut impl Read) -> io::Result<&[u8]> {
        let size = self.frame(file)?;
        if size == 0 {
            return Ok(&[]);
        }
        self.gunzip.setCheckCrcs(false);
        self.gunzip
            .decompressInto(&self.member[..size], &mut self.decoded)?;
        Ok(&self.decoded)
    }

    pub(super) fn next(&mut self, file: &mut impl Read) -> io::Result<&[u8]> {
        let size = self.frame(file)?;
        if size == 0 {
            return Ok(&[]);
        }
        let block = &self.member[..size];
        let h = Bgzf::BLOCK_HEADER_LENGTH;
        // GzipCodec checks length and CRC but can accept a payload
        // completed before its end. Reject even a single spare byte.
        if self
            .prefix
            .inflate(
                &block[h..size - Bgzf::BLOCK_FOOTER_LENGTH - 1],
                &mut self.decoded,
            )
            .is_ok()
        {
            return Err(io::Error::other("trailing bytes inside BGZF member"));
        }
        self.gunzip.setCheckCrcs(true);
        self.gunzip.decompressInto(block, &mut self.decoded)?;
        Ok(&self.decoded)
    }
}

fn vcf(mut file: impl Read + Seek, compressed: bool) -> Result<u8> {
    const MAGIC: &[u8] = b"##fileformat=VCFv4.";
    let mut prefix = [0; MAGIC.len()];
    if compressed {
        // Reserve space in the physical read budget for the end and a
        // look at the next member. A split signature consumes at most
        // MAGIC.len() nonempty members and at most 64 KiB + 18 decoded.
        let mut marker = Bgzf::EMPTY_GZIP_BLOCK;
        let len = marker.len() as i64;
        let end = file.seek(SeekFrom::End(-len)).map_err(|_| VcfEnd)?;
        file.read_exact(&mut marker).map_err(|_| VcfEnd)?;
        if marker != Bgzf::EMPTY_GZIP_BLOCK {
            return Err(VcfEnd);
        }
        file.rewind().map_err(|_| VcfBlock)?;
        let mut blocks = VcfBlocks::new();
        let limit = (RAW - 2 * marker.len()) as u64;
        let mut input = file.take(limit.min(end));
        let mut rest = &mut prefix[..];
        while !rest.is_empty() {
            let bytes = blocks.next(&mut input).map_err(|_| VcfBlock)?;
            if bytes.is_empty() {
                return Err(VcfEnd);
            }
            let n = bytes.len().min(rest.len());
            rest[..n].copy_from_slice(&bytes[..n]);
            rest = &mut rest[n..];
        }
        if input.limit() != 0 {
            input
                .into_inner()
                .read_exact(&mut marker)
                .map_err(|_| VcfEnd)?;
            if marker == Bgzf::EMPTY_GZIP_BLOCK {
                return Err(VcfEnd);
            }
        }
    } else {
        file.read_exact(&mut prefix).map_err(|_| VcfMagic)?;
    }
    if prefix != MAGIC {
        return Err(VcfMagic);
    }
    Ok(HOLDS)
}
