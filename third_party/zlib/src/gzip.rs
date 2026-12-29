//! Gzip framing for BFQ files with Picard's unfinished-stream semantics.
//!
//! A failure in the middle of a pair leaves all previously emitted blocks
//! visible. Finishing a stream is therefore an explicit operation. Ordinary
//! drop never writes a block, a checksum or a length.
//!
//! Java compresses with zlib. This file follows zlib 1.3.1 for the blocks of level 0 (deflate.c).
//! It is an altered version, written in Rust, and not the original software. Its notice is in
//! ../LICENSE. The format is that of RFC 1952.
use super::{huffman::Bits, matcher::Matcher};
use std::io::{self, Write};

const CRC_TABLE: [u32; 256] = {
    let mut table = [0; 256];
    let mut i = 0;
    while i < 256 {
        let mut v = i as u32;
        let mut n = 8;
        while n != 0 {
            v = (v >> 1) ^ if v & 1 != 0 { 0xedb8_8320 } else { 0 };
            n -= 1;
        }
        table[i] = v;
        i += 1;
    }
    table
};

// Each successive slice advances the original CRC table by one zero
// byte. The remaining bytes in a chunk then contribute independently.
static SLICES: [[u32; 256]; 8] = {
    let mut slices = [CRC_TABLE; 8];
    let mut n = 1;
    while n < 8 {
        let mut i = 0;
        while i < 256 {
            let prev = slices[n - 1][i];
            slices[n][i] = (prev >> 8) ^ CRC_TABLE[(prev as u8) as usize];
            i += 1;
        }
        n += 1;
    }
    slices
};

fn update_crc(mut crc: u32, bytes: &[u8]) -> u32 {
    let (blocks, tail) = bytes.as_chunks::<8>();
    for &[a, b, c, d, e, f, g, h] in blocks {
        let [a, b, c, d] = (u32::from_le_bytes([a, b, c, d]) ^ crc).to_le_bytes();
        crc = SLICES[7][a as usize]
            ^ SLICES[6][b as usize]
            ^ SLICES[5][c as usize]
            ^ SLICES[4][d as usize]
            ^ SLICES[3][e as usize]
            ^ SLICES[2][f as usize]
            ^ SLICES[1][g as usize]
            ^ SLICES[0][h as usize];
    }
    for &b in tail {
        crc = (crc >> 8) ^ CRC_TABLE[usize::from(crc as u8 ^ b)];
    }
    crc
}

/// A stored DEFLATE block has a five-byte header. The Java deflater can
/// write a full block to its caller, or stage one in its smaller buffer.
/// If it consumes the last input while staging, some of the encoded bytes
/// remain there until another write or an explicit finish.
#[derive(Default)]
struct Stored {
    pending: Vec<u8>,
    deferred: Vec<u8>,
}
impl Stored {
    fn feed(&mut self, mut data: &[u8], bits: &mut Bits, out: &mut impl Write) -> io::Result<()> {
        const WINDOW: usize = 1 << 15;
        const BUFFER: usize = 128 * 1024;
        const STAGING: usize = 2 * WINDOW;
        const HEADER: usize = 5;
        let mut left = BUFFER - self.deferred.len();
        if !self.deferred.is_empty() {
            out.write_all(&self.deferred)?;
            self.deferred.clear();
        }
        while self.pending.len() + data.len() >= WINDOW {
            // Emit directly until the next complete block no longer fits.
            if left >= WINDOW + HEADER {
                let cap = usize::from(u16::MAX).min(left - HEADER);
                let n = data.len().min(cap - self.pending.len());
                let (chunk, rest) = data.split_at(n);
                left -= HEADER + self.pending.len() + n;
                if self.pending.is_empty() {
                    bits.stored(chunk, false);
                } else {
                    self.pending.extend_from_slice(chunk);
                    bits.stored(&self.pending, false);
                    self.pending.clear();
                }
                out.write_all(&bits.drain())?;
                data = rest;
            } else {
                // Read up to one 64 KiB staging window. Space for the header
                // may leave up to five source bytes for the following block.
                let take = data.len().min(STAGING - self.pending.len());
                let (chunk, rest) = data.split_at(take);
                self.pending.extend_from_slice(chunk);
                let n = self.pending.len().min(STAGING - HEADER);
                bits.stored(&self.pending[..n], false);
                self.pending.drain(..n);
                let encoded = bits.drain();
                out.write_all(&encoded[..left])?;
                if rest.is_empty() {
                    self.deferred.extend_from_slice(&encoded[left..]);
                    return Ok(());
                }
                out.write_all(&encoded[left..])?;
                left = BUFFER - (encoded.len() - left);
                data = rest;
            }
        }
        self.pending.extend_from_slice(data);
        Ok(())
    }
}

/// Produce one independent, unframed JDK DEFLATE payload. The BGZF
/// writer owns the envelope, CRC and stored-block overflow fallback.
pub fn deflate_raw(data: &[u8], level: i32) -> io::Result<Vec<u8>> {
    let mut bits = Bits::default();
    match level {
        0 => {
            let mut chunks = data.chunks(u16::MAX as usize).peekable();
            while let Some(chunk) = chunks.next() {
                bits.stored(chunk, chunks.peek().is_none());
            }
            if data.is_empty() {
                bits.stored(&[], true);
            }
        }
        -1 | 1..=9 => {
            let mut matcher = Matcher::new(if level == -1 { 6 } else { level as u8 });
            matcher.feed(data, true, &mut bits);
        }
        _ => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "invalid compression level",
            ));
        }
    }
    Ok(bits.drain())
}

enum Encoder {
    Deflate(Box<Matcher>),
    Stored(Stored),
}

pub struct GzipWriter<W> {
    out: W,
    encoder: Encoder,
    bits: Bits,
    crc: u32,
    length: u32,
    closed: bool,
}

impl<W: Write> GzipWriter<W> {
    pub fn new(mut out: W, level: i32) -> io::Result<Self> {
        let encoder = match level {
            0 => Encoder::Stored(Stored::default()),
            -1 | 1..=9 => Encoder::Deflate(Box::new(Matcher::new(if level == -1 {
                6
            } else {
                level as u8
            }))),
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "invalid compression level",
                ));
            }
        };
        out.write_all(&[0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 0xff])?;
        Ok(Self {
            out,
            encoder,
            bits: Bits::default(),
            crc: !0,
            length: 0,
            closed: false,
        })
    }
    /// Used to observe the exact bytes visible before close in differential tests.
    #[allow(dead_code)]
    pub fn get_ref(&self) -> &W {
        &self.out
    }
    /// The output, for a caller that takes the bytes from it.
    pub fn get_mut(&mut self) -> &mut W {
        &mut self.out
    }
    pub fn finish(&mut self) -> io::Result<()> {
        if !self.closed {
            self.closed = true;
            match &mut self.encoder {
                Encoder::Stored(s) => {
                    self.out.write_all(&s.deferred)?;
                    self.bits.stored(&s.pending, true);
                }
                Encoder::Deflate(m) => m.feed(&[], true, &mut self.bits),
            }
            self.out.write_all(&self.bits.drain())?;
            self.out.write_all(&(!self.crc).to_le_bytes())?;
            self.out.write_all(&self.length.to_le_bytes())?;
        }
        self.out.flush()
    }
}
impl<W: Write> Write for GzipWriter<W> {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        if self.closed {
            return Err(io::Error::new(io::ErrorKind::BrokenPipe, "Stream closed"));
        }
        if data.is_empty() {
            return Ok(0);
        }
        self.crc = update_crc(self.crc, data);
        self.length = self.length.wrapping_add(data.len() as u32);
        match &mut self.encoder {
            Encoder::Stored(s) => {
                s.feed(data, &mut self.bits, &mut self.out)?;
                return Ok(data.len());
            }
            Encoder::Deflate(m) => m.feed(data, false, &mut self.bits),
        }
        let written = self.bits.drain();
        if !written.is_empty() {
            self.out.write_all(&written)?;
        }
        Ok(data.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        self.out.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    const HEADER: &[u8] = &[31, 139, 8, 0, 0, 0, 0, 0, 0, 255];

    #[test]
    fn crc_matches_scalar_for_every_tail_and_split() {
        assert_eq!(!update_crc(!0, b"123456789"), 0xcbf4_3926);
        let bytes: [u8; 531] = std::array::from_fn(|i| (i * 189 + i / 11) as u8);
        for start in [!0, 0, 0x1f52_f00d] {
            let mut scalar = start;
            for split in 0..=bytes.len() {
                assert_eq!(update_crc(start, &bytes[..split]), scalar);
                assert_eq!(
                    update_crc(scalar, &bytes[split..]),
                    update_crc(start, &bytes)
                );
                if let Some(&b) = bytes.get(split) {
                    scalar = (scalar >> 8) ^ CRC_TABLE[usize::from(scalar as u8 ^ b)];
                }
            }
        }
    }

    #[test]
    fn failed_bfq_write_keeps_only_emitted_bytes() {
        let mut out = Vec::new();
        {
            let mut stream = GzipWriter::new(&mut out, 5).unwrap();
            stream.write_all(&[2, 0, 0, 0, b'x', 0]).unwrap();
            stream.flush().unwrap();
        }
        assert_eq!(out, HEADER);
    }
    #[test]
    fn finish_matches_picard_and_is_idempotent() {
        let mut stream = GzipWriter::new(Vec::new(), 5).unwrap();
        stream.write_all(b"A").unwrap();
        assert_eq!(stream.get_ref(), HEADER);
        stream.finish().unwrap();
        stream.finish().unwrap();
        assert_eq!(
            &stream.get_ref()[10..],
            &[0x73, 4, 0, 0x8b, 0x9e, 0xd9, 0xd3, 1, 0, 0, 0]
        );
        assert_eq!(
            stream.write(b"x").unwrap_err().kind(),
            io::ErrorKind::BrokenPipe
        );
    }
    #[test]
    fn stored_block_waits_for_the_next_write() {
        let mut stream = GzipWriter::new(Vec::new(), 0).unwrap();
        stream.write_all(&vec![0; 180000]).unwrap();
        assert_eq!(stream.get_ref().len(), 10 + 131072);
        stream.write_all(&[1]).unwrap();
        assert_eq!(stream.get_ref().len(), 10 + 180000 + 3 * 5);
        stream.finish().unwrap();
        assert_eq!(stream.get_ref().len(), 10 + 180001 + 4 * 5 + 8);
    }
}
