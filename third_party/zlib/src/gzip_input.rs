//! Incremental gzip input with the read boundaries of the JDK inflater.
//! The compressed input buffer is filled after parsing the first header.
//! Return output as soon as the current input or output window is exhausted.
//! Verify a member trailer only on the read after its final output bytes.
use super::gzip::CRC_TABLE;
use std::io::{self, Read};

const ORDER: [usize; 19] = [
    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
];
const WINDOW: usize = 32768;
const MASK: usize = WINDOW - 1;
const FAST_BITS: usize = 9;

fn crc(crc: u32, byte: u8) -> u32 {
    (crc >> 8) ^ CRC_TABLE[((crc as u8) ^ byte) as usize]
}
fn invalid(message: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

enum DecodeError {
    More,
    Invalid(&'static str),
}
use DecodeError::{Invalid, More};
type Decoded<T> = Result<T, DecodeError>;

/// On input exhaustion the current symbol or block header can be retried
/// from its initial bit position. Earlier complete codes are never replayed.
struct Bits {
    bytes: Vec<u8>,
    at: usize,
}
impl Bits {
    fn remaining(&self) -> usize {
        self.bytes.len() * 8 - self.at
    }
    fn peek(&self) -> u32 {
        let start = self.at / 8;
        let a = &self.bytes[start..];
        let word = match a {
            [p, q, r, ..] => u32::from_le_bytes([*p, *q, *r, 0]),
            [p, q] => u32::from_le_bytes([*p, *q, 0, 0]),
            [p] => u32::from(*p),
            [] => 0,
        };
        word >> (self.at % 8)
    }
    fn take(&mut self, n: usize) -> Decoded<usize> {
        if self.remaining() < n {
            return Err(More);
        }
        let v = self.peek() as usize & ((1 << n) - 1);
        self.at += n;
        Ok(v)
    }
    fn align(&mut self) {
        self.at = self.at.next_multiple_of(8);
    }
    fn refill<R: Read>(&mut self, source: &mut R, capacity: usize) -> io::Result<()> {
        let consumed = self.at / 8;
        let saved = self.bytes.len() - consumed;
        self.bytes.copy_within(consumed.., 0);
        self.at %= 8;
        self.bytes.resize(saved + capacity, 0);
        let result = source.read(&mut self.bytes[saved..]);
        self.bytes
            .truncate(saved + result.as_ref().copied().unwrap_or(0));
        if result? == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "Unexpected end of ZLIB input stream",
            ));
        }
        Ok(())
    }
}

struct Tree {
    fast: [u16; 1 << FAST_BITS],
    counts: [usize; 16],
    first: [usize; 16],
    start: [usize; 16],
    symbols: Vec<u16>,
    max: usize,
}
impl Tree {
    fn new(lengths: &[u8], message: &'static str, code_lengths: bool) -> Decoded<Self> {
        let mut table = Self {
            fast: [0; 1 << FAST_BITS],
            counts: [0; 16],
            first: [0; 16],
            start: [0; 16],
            symbols: vec![0; lengths.len()],
            max: 0,
        };
        for &len in lengths {
            if len != 0 {
                table.counts[len as usize] += 1;
                table.max = table.max.max(len as usize);
            }
        }
        let mut next = [0usize; 16];
        for width in 1..=15 {
            table.first[width] = (table.first[width - 1] + table.counts[width - 1]) * 2;
            if table.first[width] + table.counts[width] > 1 << width {
                return Err(Invalid(message));
            }
            table.start[width] = table.start[width - 1] + table.counts[width - 1];
            next[width] = table.start[width];
        }
        if table.max != 0
            && (code_lengths || table.max > 1)
            && table.first[15] + table.counts[15] != 1 << 15
        {
            return Err(Invalid(message));
        }
        for (symbol, &len) in lengths.iter().enumerate() {
            let n = len as usize;
            if n == 0 {
                continue;
            }
            table.symbols[next[n]] = symbol as u16;
            if n <= FAST_BITS {
                let code = table.first[n] + next[n] - table.start[n];
                let key = code.reverse_bits() >> (usize::BITS as usize - n);
                for k in (key..table.fast.len()).step_by(1 << n) {
                    table.fast[k] = ((symbol as u16) << 4) | u16::from(len);
                }
            }
            next[n] += 1;
        }
        Ok(table)
    }
    #[inline]
    fn decode(&self, bits: &mut Bits, message: &'static str) -> Decoded<usize> {
        let available = bits.remaining();
        let block = bits.peek();
        let slot = self.fast[block as usize & ((1 << FAST_BITS) - 1)];
        if slot != 0 {
            let n = usize::from(slot & 15);
            if available < n {
                return Err(More);
            }
            bits.at += n;
            return Ok(usize::from(slot >> 4));
        }
        let code = block.reverse_bits();
        for width in FAST_BITS + 1..=self.max {
            let prefix = (code >> (32 - width)) as usize;
            let k = prefix.wrapping_sub(self.first[width]);
            if k < self.counts[width] {
                if available < width {
                    return Err(More);
                }
                bits.at += width;
                return Ok(usize::from(self.symbols[self.start[width] + k]));
            }
        }
        if available < self.max.max(1) {
            Err(More)
        } else {
            Err(Invalid(message))
        }
    }
}

struct Trees {
    values: Tree,
    distances: Tree,
}
impl Trees {
    fn fixed() -> Decoded<Self> {
        let mut lengths = [8; 288];
        lengths[144..256].fill(9);
        lengths[256..280].fill(7);
        Ok(Self {
            values: Tree::new(&lengths, "invalid literal/lengths set", false)?,
            distances: Tree::new(&[5; 32], "invalid distances set", false)?,
        })
    }
    fn dynamic(bits: &mut Bits) -> Decoded<Self> {
        let nl = bits.take(5)? + 257;
        let nd = bits.take(5)? + 1;
        let nc = bits.take(4)? + 4;
        if nl > 286 || nd > 30 {
            return Err(Invalid("too many length or distance symbols"));
        }
        let mut codes = [0u8; 19];
        for &i in &ORDER[..nc] {
            codes[i] = bits.take(3)? as u8;
        }
        let alphabet = Tree::new(&codes, "invalid code lengths set", true)?;
        let mut lengths = [0u8; 316];
        let mut used = 0;
        while used < nl + nd {
            // For an empty code-length alphabet zlib installs two one-bit
            // entries with value zero. It still reads one bit per length.
            // A truncated table can therefore hit EOF before the EOB check.
            let code = if alphabet.max == 0 {
                bits.take(1)?;
                0
            } else {
                alphabet.decode(bits, "invalid code lengths set")?
            };
            let (value, n) = match code {
                0..=15 => (code as u8, 1),
                16 if used > 0 => (lengths[used - 1], 3 + bits.take(2)?),
                17 => (0, 3 + bits.take(3)?),
                18 => (0, 11 + bits.take(7)?),
                _ => return Err(Invalid("invalid bit length repeat")),
            };
            if used + n > nl + nd {
                return Err(Invalid("invalid bit length repeat"));
            }
            lengths[used..used + n].fill(value);
            used += n;
        }
        if lengths[256] == 0 {
            return Err(Invalid("invalid code -- missing end-of-block"));
        }
        Ok(Self {
            values: Tree::new(&lengths[..nl], "invalid literal/lengths set", false)?,
            distances: Tree::new(&lengths[nl..nl + nd], "invalid distances set", false)?,
        })
    }
    #[inline]
    fn token(&self, bits: &mut Bits) -> Decoded<Token> {
        let code = self.values.decode(bits, "invalid literal/length code")?;
        let length = match code {
            0..=255 => return Ok(Token::Byte(code as u8)),
            256 => return Ok(Token::End),
            257..=264 => code - 254,
            265..=284 => {
                let extra = (code - 261) / 4;
                3 + ((4 + (code - 265) % 4) << extra) + bits.take(extra)?
            }
            285 => 258,
            _ => return Err(Invalid("invalid literal/length code")),
        };
        let index = self.distances.decode(bits, "invalid distance code")?;
        let distance = match index {
            0..=3 => index + 1,
            4..=29 => {
                let extra = index / 2 - 1;
                1 + ((2 + index % 2) << extra) + bits.take(extra)?
            }
            _ => return Err(Invalid("invalid distance code")),
        };
        Ok(Token::Copy(length, distance))
    }
}

enum Token {
    Byte(u8),
    Copy(usize, usize),
    End,
}
enum Block {
    Header,
    Stored(usize),
    Coded(Box<Trees>),
    Trailer,
    Done,
}
fn block_header(bits: &mut Bits) -> Decoded<(bool, Block)> {
    let last = bits.take(1)? != 0;
    let block = match bits.take(2)? {
        0 => {
            bits.align();
            let n = bits.take(16)?;
            if n ^ bits.take(16)? != 65535 {
                return Err(Invalid("invalid stored block lengths"));
            }
            Block::Stored(n)
        }
        1 => Block::Coded(Box::new(Trees::fixed()?)),
        2 => Block::Coded(Box::new(Trees::dynamic(bits)?)),
        _ => return Err(Invalid("invalid block type")),
    };
    Ok((last, block))
}

/// Bounded gzip input for regular files and CBCL's in-memory tile blocks.
/// The caller provides the compressed read size selected by the Java code.
pub struct GzipReader<R> {
    source: R,
    capacity: usize,
    bits: Bits,
    block: Block,
    last: bool,
    pending: Option<Token>,
    window: Vec<u8>,
    produced: u64,
    checksum: u32,
    eof_seen: bool,
}
impl<R: Read> GzipReader<R> {
    pub fn new(source: R, capacity: usize) -> io::Result<Self> {
        if capacity == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "Buffer size <= 0",
            ));
        }
        let mut s = Self {
            source,
            capacity,
            bits: Bits {
                bytes: Vec::new(),
                at: 0,
            },
            block: Block::Header,
            last: false,
            pending: None,
            window: Vec::new(),
            produced: 0,
            checksum: u32::MAX,
            eof_seen: false,
        };
        s.header()?;
        Ok(s)
    }
    fn byte(&mut self) -> io::Result<u8> {
        if self.bits.remaining() >= 8 {
            let b = self.bits.bytes[self.bits.at / 8];
            self.bits.at += 8;
            return Ok(b);
        }
        let mut b = [0u8];
        if self.source.read(&mut b)? == 0 {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
        Ok(b[0])
    }
    fn short(&mut self) -> io::Result<u16> {
        Ok(u16::from_le_bytes([self.byte()?, self.byte()?]))
    }
    fn word(&mut self) -> io::Result<u32> {
        Ok(u32::from(self.short()?) | (u32::from(self.short()?) << 16))
    }
    fn header(&mut self) -> io::Result<()> {
        let mut check = u32::MAX;
        let mut next = || -> io::Result<u8> {
            let byte = self.byte()?;
            check = crc(check, byte);
            Ok(byte)
        };
        if [next()?, next()?] != [31, 139] {
            return Err(invalid("Not in GZIP format"));
        }
        if next()? != 8 {
            return Err(invalid("Unsupported compression method"));
        }
        let flags = next()?;
        for _ in 0..6 {
            next()?;
        }
        if flags & 4 != 0 {
            let extra = u16::from_le_bytes([next()?, next()?]);
            for _ in 0..extra {
                next()?;
            }
        }
        for bit in [8, 16] {
            if flags & bit != 0 {
                while next()? != 0 {}
            }
        }
        if flags & 2 != 0 && self.short()? != (!check) as u16 {
            return Err(invalid("Corrupt GZIP header"));
        }
        Ok(())
    }
    fn trailer(&mut self) -> io::Result<()> {
        self.eof_seen = true;
        if self.word()? != !self.checksum || self.word()? != self.produced as u32 {
            return Err(invalid("Corrupt GZIP trailer"));
        }
        // After a valid member a failed next header, including a short
        // trailing suffix, is an ordinary end of input in GZIPInputStream.
        if self.header().is_err() {
            self.block = Block::Done;
        } else {
            self.block = Block::Header;
            self.produced = 0;
            self.checksum = u32::MAX;
        }
        Ok(())
    }
    pub fn available(&self) -> bool {
        !self.eof_seen && !matches!(self.block, Block::Trailer | Block::Done)
    }
    fn end_block(&mut self) {
        if self.last {
            self.bits.align();
            self.block = Block::Trailer;
        } else {
            self.block = Block::Header;
        }
    }
    #[inline]
    fn emit(&mut self, out: &mut [u8], n: &mut usize, byte: u8) {
        out[*n] = byte;
        *n += 1;
        self.produced += 1;
    }

    // During a read, the caller's output is the newest part of the history.
    // Only the initial prefix of a match can predate this output slice.
    #[inline]
    fn copy_match(&mut self, out: &mut [u8], n: &mut usize, distance: usize, count: usize) {
        if count == 0 {
            return;
        }
        let end = *n + count;
        if distance > *n {
            let pos = (self.produced as usize).wrapping_sub(distance) & MASK;
            let old = (distance - *n).min(count);
            let first = old.min(WINDOW - pos);
            out[*n..*n + first].copy_from_slice(&self.window[pos..pos + first]);
            if old > first {
                out[*n + first..*n + old].copy_from_slice(&self.window[..old - first]);
            }
            *n += old;
        }
        Self::expand_copy(out, n, end, distance);
        self.produced += count as u64;
    }

    #[inline]
    fn expand_copy(out: &mut [u8], n: &mut usize, end: usize, distance: usize) {
        if *n < end {
            let start = *n - distance;
            if distance == 1 {
                let byte = out[start];
                out[*n..end].fill(byte);
            } else {
                // Double the available prefix on overlapping back-references.
                while *n < end {
                    let take = (end - *n).min(*n - start);
                    out.copy_within(start..start + take, *n);
                    *n += take;
                }
            }
        }
        *n = end;
    }

    // Limit this path to complete short codes and copies wholly inside
    // the current read. Leave the first unhandled token for Trees::token,
    // including EOB, errors and copies that continue into a later read.
    #[inline]
    fn coded_run(&self, trees: &Trees, out: &mut [u8], n: &mut usize) -> usize {
        const LENGTH: [(u16, u8); 29] = [
            (3, 0),
            (4, 0),
            (5, 0),
            (6, 0),
            (7, 0),
            (8, 0),
            (9, 0),
            (10, 0),
            (11, 1),
            (13, 1),
            (15, 1),
            (17, 1),
            (19, 2),
            (23, 2),
            (27, 2),
            (31, 2),
            (35, 3),
            (43, 3),
            (51, 3),
            (59, 3),
            (67, 4),
            (83, 4),
            (99, 4),
            (115, 4),
            (131, 5),
            (163, 5),
            (195, 5),
            (227, 5),
            (258, 0),
        ];
        const DISTANCE: [(u16, u8); 30] = [
            (1, 0),
            (2, 0),
            (3, 0),
            (4, 0),
            (5, 1),
            (7, 1),
            (9, 2),
            (13, 2),
            (17, 3),
            (25, 3),
            (33, 4),
            (49, 4),
            (65, 5),
            (97, 5),
            (129, 6),
            (193, 6),
            (257, 7),
            (385, 7),
            (513, 8),
            (769, 8),
            (1025, 9),
            (1537, 9),
            (2049, 10),
            (3073, 10),
            (4097, 11),
            (6145, 11),
            (8193, 12),
            (12289, 12),
            (16385, 13),
            (24577, 13),
        ];
        const KEY: usize = (1 << FAST_BITS) - 1;
        // A short match consumes at most 9 + 5 + 9 + 13 bits.
        const LAST_START: usize = 64 - 2 * FAST_BITS - 5 - 13;
        let mut at = self.bits.at;
        let mut written = *n;
        'run: while written < out.len() {
            let byte = at / 8;
            let Some(chunk) = self.bits.bytes[byte..].first_chunk::<8>() else {
                break;
            };
            let bits = u64::from_le_bytes(*chunk);
            let origin = byte * 8;
            loop {
                let word = bits >> (at - origin);
                let ll = trees.values.fast[word as usize & KEY];
                if ll == 0 {
                    break 'run;
                }
                let code = usize::from(ll >> 4);
                let mut used = usize::from(ll & 15);
                if code < 256 {
                    out[written] = code as u8;
                    written += 1;
                } else {
                    if !(257..=285).contains(&code) {
                        break 'run;
                    }
                    let (base, extra) = LENGTH[code - 257];
                    let len = usize::from(base) + ((word >> used) as usize & ((1 << extra) - 1));
                    used += usize::from(extra);
                    let dd = trees.distances.fast[(word >> used) as usize & KEY];
                    if dd == 0 || dd >> 4 >= 30 {
                        break 'run;
                    }
                    used += usize::from(dd & 15);
                    let (base, extra) = DISTANCE[usize::from(dd >> 4)];
                    let distance =
                        usize::from(base) + ((word >> used) as usize & ((1 << extra) - 1));
                    used += usize::from(extra);
                    if len > out.len() - written || distance > written {
                        break 'run;
                    }
                    let end = written + len;
                    Self::expand_copy(out, &mut written, end, distance);
                }
                at += used;
                if written == out.len() {
                    break 'run;
                }
                if at - origin > LAST_START {
                    break;
                }
            }
        }
        *n = written;
        at
    }

    fn decode(&mut self, out: &mut [u8], n: &mut usize) -> Decoded<()> {
        let result = self.decode_window(out, n);
        // Commit even a partial prefix on input exhaustion or a bad symbol.
        // The trailer is consumed by a later read as in GZIPInputStream.
        if *n != 0 {
            self.checksum = super::gzip::update_crc(self.checksum, &out[..*n]);
            // A completed member cannot refer back to its window. Most BGZF
            // members fit into a single read and never allocate history.
            if matches!(self.block, Block::Trailer | Block::Done) {
                return result;
            }
            self.window.resize(WINDOW, 0);
            let keep = (*n).min(WINDOW);
            let start = (self.produced as usize).wrapping_sub(keep) & MASK;
            let first = keep.min(WINDOW - start);
            let tail = &out[*n - keep..*n];
            self.window[start..start + first].copy_from_slice(&tail[..first]);
            if keep > first {
                self.window[..keep - first].copy_from_slice(&tail[first..]);
            }
        }
        result
    }

    fn decode_window(&mut self, out: &mut [u8], n: &mut usize) -> Decoded<()> {
        loop {
            if let Some(token) = self.pending.take() {
                match token {
                    Token::End => self.end_block(),
                    Token::Byte(byte) => {
                        if *n == out.len() {
                            self.pending = Some(Token::Byte(byte));
                            return Ok(());
                        }
                        self.emit(out, n, byte);
                    }
                    Token::Copy(length, distance) => {
                        if distance as u64 > self.produced {
                            self.pending = Some(Token::Copy(length, distance));
                            return Err(Invalid("invalid distance too far back"));
                        }
                        let count = length.min(out.len() - *n);
                        self.copy_match(out, n, distance, count);
                        if count < length {
                            self.pending = Some(Token::Copy(length - count, distance));
                            return Ok(());
                        }
                    }
                }
                continue;
            }
            if let Block::Coded(trees) = &self.block {
                let start = *n;
                self.bits.at = self.coded_run(trees, out, n);
                self.produced += (*n - start) as u64;
            }
            match &mut self.block {
                Block::Header => {
                    let at = self.bits.at;
                    match block_header(&mut self.bits) {
                        Ok((last, block)) => {
                            self.last = last;
                            self.block = block;
                        }
                        Err(e) => {
                            self.bits.at = at;
                            return Err(e);
                        }
                    }
                }
                Block::Stored(0) => self.end_block(),
                Block::Stored(left) => {
                    if *n == out.len() {
                        return Ok(());
                    }
                    let count = (*left).min(self.bits.remaining() / 8).min(out.len() - *n);
                    if count == 0 {
                        return Err(More);
                    }
                    *left -= count;
                    let pos = self.bits.at / 8;
                    self.bits.at += count * 8;
                    out[*n..*n + count].copy_from_slice(&self.bits.bytes[pos..pos + count]);
                    *n += count;
                    self.produced += count as u64;
                }
                Block::Coded(trees) => {
                    let at = self.bits.at;
                    match trees.token(&mut self.bits) {
                        Ok(token) => self.pending = Some(token),
                        Err(e) => {
                            self.bits.at = at;
                            return Err(e);
                        }
                    }
                }
                Block::Trailer | Block::Done => return Ok(()),
            }
        }
    }
}
impl<R: Read> Read for GzipReader<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        loop {
            match self.block {
                Block::Done => return Ok(0),
                Block::Trailer => {
                    // GZIPInputStream retries a failed trailer from the same
                    // remaining inflater bytes. Bytes already read from the
                    // underlying stream, in contrast, stay consumed.
                    let at = self.bits.at;
                    if let Err(error) = self.trailer() {
                        self.bits.at = at;
                        return Err(error);
                    }
                    continue;
                }
                _ => {}
            }
            let mut n = 0;
            match self.decode(out, &mut n) {
                Err(Invalid(message)) => return Err(invalid(message)),
                Err(More) if n == 0 => self.bits.refill(&mut self.source, self.capacity)?,
                _ if n > 0 => return Ok(n),
                _ => {}
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gzip::GzipWriter;
    use std::io::Write;

    fn gzip(bytes: &[u8], level: i32) -> Vec<u8> {
        let mut out = Vec::new();
        let mut writer = GzipWriter::new(&mut out, level).unwrap();
        writer.write_all(bytes).unwrap();
        writer.finish().unwrap();
        out
    }

    #[test]
    fn stored_block_stops_at_the_compressed_input_boundary() {
        let member = gzip(b"abcdefgh", 0);
        let mut stream = GzipReader::new(member.as_slice(), 7).unwrap();
        let mut output = [0; 16];
        // The first seven bytes hold the five-byte stored block header and two bytes.
        assert_eq!(stream.read(&mut output).unwrap(), 2);
        assert!(stream.available());
        assert_eq!(stream.read(&mut output[2..]).unwrap(), 6);
        assert_eq!(&output[..8], b"abcdefgh");
        assert!(!stream.available());
        assert_eq!(stream.read(&mut output).unwrap(), 0);
    }

    #[test]
    fn dynamic_codes_and_overlapping_copies_survive_tiny_input_windows() {
        let source = (0..180_000)
            .map(|i| b"ACTGACCGGNNANCGTAACGG"[i % 21])
            .collect::<Vec<_>>();
        let compressed = gzip(&source, 5);
        for capacity in [1, 7, 512, 65536] {
            let mut stream = GzipReader::new(compressed.as_slice(), capacity).unwrap();
            let mut data = Vec::new();
            stream.read_to_end(&mut data).unwrap();
            assert_eq!(data.len(), source.len());
            assert!(data == source);
        }
    }

    #[test]
    fn gzip_trailer_error_follows_the_last_decoded_bytes() {
        let mut member = gzip(b"12345", 6);
        let n = member.len();
        member[n - 8] ^= 1;
        let mut stream = GzipReader::new(member.as_slice(), 512).unwrap();
        let mut output = [0; 10];
        assert_eq!(stream.read(&mut output).unwrap(), 5);
        assert_eq!(&output[..5], b"12345");
        assert_eq!(
            stream.read(&mut output).unwrap_err().to_string(),
            "Corrupt GZIP trailer"
        );
    }

    #[test]
    fn next_member_starts_on_a_separate_read_and_tail_is_ignored() {
        let mut members = gzip(b"ACGT", 6);
        members.extend(gzip(b"TT", 6));
        members.extend(b"incomplete suffix");
        let mut stream = GzipReader::new(members.as_slice(), 65536).unwrap();
        let mut output = [0; 32];
        assert_eq!(stream.read(&mut output).unwrap(), 4);
        assert!(!stream.available());
        assert_eq!(stream.read(&mut output[4..]).unwrap(), 2);
        assert_eq!(&output[..6], b"ACGTTT");
        assert_eq!(stream.read(&mut output).unwrap(), 0);
    }

    #[test]
    fn empty_code_length_alphabet_uses_one_bit_per_length() {
        let mut input = vec![31, 139, 8, 0, 0, 0, 0, 0, 2, 255, 5];
        input.resize(10 + 35, 0);
        let mut dst = [0; 7];
        let mut partial = GzipReader::new(input.as_slice(), 512).unwrap();
        assert_eq!(
            partial.read(&mut dst).unwrap_err().kind(),
            io::ErrorKind::UnexpectedEof
        );
        input.push(0);
        let mut complete = GzipReader::new(input.as_slice(), 512).unwrap();
        assert_eq!(
            complete.read(&mut dst).unwrap_err().to_string(),
            "invalid code -- missing end-of-block"
        );
    }

    #[test]
    fn failed_trailer_replays_only_the_buffered_bytes() {
        let mut member = gzip(b"abc", 0);
        let split = member.len() - 8;
        member[split..].fill(0);
        let mut stream = GzipReader::new(member.as_slice(), split - 10).unwrap();
        let mut dst = [0; 8];
        assert_eq!(stream.read(&mut dst).unwrap(), 3);
        for _ in 0..2 {
            assert_eq!(
                stream.read(&mut dst).unwrap_err().to_string(),
                "Corrupt GZIP trailer"
            );
        }
        assert_eq!(
            stream.read(&mut dst).unwrap_err().kind(),
            io::ErrorKind::UnexpectedEof
        );
        let mut buffered = GzipReader::new(member.as_slice(), 512).unwrap();
        assert_eq!(buffered.read(&mut dst).unwrap(), 3);
        for _ in 0..3 {
            assert_eq!(
                buffered.read(&mut dst).unwrap_err().to_string(),
                "Corrupt GZIP trailer"
            );
        }
    }
}
