//! The wire format of `Boot.call` (docs/BOUNDARY.md, "Wire format").
//!
//! Every integer is little-endian. A request is a `u32` payload length followed
//! by the payload; a response payload starts at offset 0 of the response
//! buffer and its length travels in the status word. A Java string is an
//! `i32` length in UTF-16 code units (`-1` for null), a `u8` coder (0 Latin-1,
//! 1 UTF-16LE) and the characters, so every Java string, unpaired surrogates
//! included, crosses unchanged.

use std::fmt;

/// A malformed payload. Always a boundary bug: the core reports it as an
/// internal error.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct WireError(pub String);

impl fmt::Display for WireError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

/// A Java string: its UTF-16 code units, exactly as Java holds them.
#[derive(Clone, Default, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct JavaString(pub Vec<u16>);

impl JavaString {
    /// The UTF-16 encoding of a Rust string.
    pub fn of(s: &str) -> JavaString {
        JavaString(s.encode_utf16().collect())
    }

    /// The code units.
    pub fn units(&self) -> &[u16] {
        &self.0
    }

    /// Number of UTF-16 code units (Java's `length()`).
    pub fn len(&self) -> usize {
        self.0.len()
    }

    /// True for the empty string.
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// The string as Rust text, with U+FFFD for unpaired surrogates.
    pub fn to_string_lossy(&self) -> String {
        String::from_utf16_lossy(&self.0)
    }

    /// The string as Rust text, or None if it holds an unpaired surrogate.
    pub fn to_string_exact(&self) -> Option<String> {
        String::from_utf16(&self.0).ok()
    }

    /// True when it equals the Rust string `s`.
    pub fn eq_str(&self, s: &str) -> bool {
        self.0.iter().copied().eq(s.encode_utf16())
    }
}

impl fmt::Debug for JavaString {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Debug::fmt(&self.to_string_lossy(), f)
    }
}

impl fmt::Display for JavaString {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.to_string_lossy())
    }
}

/// Builds payloads. A request writer reserves the 4-byte length field; see
/// [`Writer::request`] and [`Writer::finish_request`].
#[derive(Clone, Debug, Default)]
pub struct Writer {
    buf: Vec<u8>,
}

impl Writer {
    /// An empty writer (no length field).
    pub fn new() -> Writer {
        Writer { buf: Vec::new() }
    }

    /// A writer for a request: the length field is reserved.
    pub fn request() -> Writer {
        Writer { buf: vec![0; 4] }
    }

    /// Empties a request writer, keeping the reserved length field.
    pub fn reset_request(&mut self) {
        self.buf.clear();
        self.buf.extend_from_slice(&[0; 4]);
    }

    /// Fills in the length field and returns the whole request buffer.
    pub fn finish_request(&mut self) -> Result<&[u8], WireError> {
        let n = self
            .buf
            .len()
            .checked_sub(4)
            .ok_or_else(|| WireError("request without a length field".into()))?;
        let n = u32::try_from(n)
            .map_err(|_| WireError(format!("request of {n} bytes is too large")))?;
        self.buf[..4].copy_from_slice(&n.to_le_bytes());
        Ok(&self.buf)
    }

    /// Bytes written so far (the length field included for a request).
    pub fn len(&self) -> usize {
        self.buf.len()
    }

    /// True when nothing was written.
    pub fn is_empty(&self) -> bool {
        self.buf.is_empty()
    }

    /// The bytes written so far.
    pub fn as_bytes(&self) -> &[u8] {
        &self.buf
    }

    /// Takes the bytes, leaving the writer empty.
    pub fn take(&mut self) -> Vec<u8> {
        std::mem::take(&mut self.buf)
    }

    /// Overwrites four bytes at `at` with `v`.
    pub fn patch_i32(&mut self, at: usize, v: i32) {
        self.buf[at..at + 4].copy_from_slice(&v.to_le_bytes());
    }

    /// Truncates to `len` bytes.
    pub fn truncate(&mut self, len: usize) {
        self.buf.truncate(len);
    }

    /// One byte.
    pub fn u8(&mut self, v: u8) -> &mut Self {
        self.buf.push(v);
        self
    }

    /// A boolean as 0 or 1.
    pub fn bool(&mut self, v: bool) -> &mut Self {
        self.u8(u8::from(v))
    }

    /// A 16-bit integer.
    pub fn i16(&mut self, v: i16) -> &mut Self {
        self.buf.extend_from_slice(&v.to_le_bytes());
        self
    }

    /// A UTF-16 code unit (Java `char`).
    pub fn u16(&mut self, v: u16) -> &mut Self {
        self.buf.extend_from_slice(&v.to_le_bytes());
        self
    }

    /// A 32-bit integer.
    pub fn i32(&mut self, v: i32) -> &mut Self {
        self.buf.extend_from_slice(&v.to_le_bytes());
        self
    }

    /// A 64-bit integer.
    pub fn i64(&mut self, v: i64) -> &mut Self {
        self.buf.extend_from_slice(&v.to_le_bytes());
        self
    }

    /// A count (`i32`), refusing one beyond `i32::MAX`.
    pub fn count(&mut self, n: usize) -> Result<&mut Self, WireError> {
        let n = i32::try_from(n).map_err(|_| WireError(format!("count {n} exceeds i32")))?;
        Ok(self.i32(n))
    }

    /// Raw bytes.
    pub fn bytes(&mut self, b: &[u8]) -> &mut Self {
        self.buf.extend_from_slice(b);
        self
    }

    /// A Java string given as code units.
    pub fn java_units(&mut self, units: &[u16]) -> Result<&mut Self, WireError> {
        self.count(units.len())?;
        if units.iter().all(|&u| u <= 0xFF) {
            self.u8(0);
            self.buf.extend(units.iter().map(|&u| u as u8));
        } else {
            self.u8(1);
            for &u in units {
                self.buf.extend_from_slice(&u.to_le_bytes());
            }
        }
        Ok(self)
    }

    /// A Java string.
    pub fn java(&mut self, s: &JavaString) -> Result<&mut Self, WireError> {
        self.java_units(&s.0)
    }

    /// A Java string, None for null.
    pub fn java_opt(&mut self, s: Option<&JavaString>) -> Result<&mut Self, WireError> {
        match s {
            None => Ok(self.i32(-1)),
            Some(s) => self.java(s),
        }
    }

    /// A Rust string as a Java string.
    pub fn str(&mut self, s: &str) -> Result<&mut Self, WireError> {
        let units: Vec<u16> = s.encode_utf16().collect();
        self.java_units(&units)
    }

    /// A nullable Java string.
    pub fn str_opt(&mut self, s: Option<&str>) -> Result<&mut Self, WireError> {
        match s {
            None => Ok(self.i32(-1)),
            Some(s) => self.str(s),
        }
    }

    /// A count, then the strings.
    pub fn strs<S: AsRef<str>>(&mut self, items: &[S]) -> Result<&mut Self, WireError> {
        self.count(items.len())?;
        for s in items {
            self.str(s.as_ref())?;
        }
        Ok(self)
    }
}

/// Reads a payload, checking every bound.
#[derive(Clone, Debug)]
pub struct Reader<'a> {
    b: &'a [u8],
    pos: usize,
}

impl<'a> Reader<'a> {
    /// A reader over `b`.
    pub fn new(b: &'a [u8]) -> Reader<'a> {
        Reader { b, pos: 0 }
    }

    /// Bytes not yet read.
    pub fn remaining(&self) -> usize {
        self.b.len() - self.pos
    }

    fn take(&mut self, n: usize) -> Result<&'a [u8], WireError> {
        if n > self.remaining() {
            return Err(WireError(format!(
                "response truncated: {n} more bytes needed, {} left",
                self.remaining()
            )));
        }
        let s = &self.b[self.pos..self.pos + n];
        self.pos += n;
        Ok(s)
    }

    fn arr<const N: usize>(&mut self) -> Result<[u8; N], WireError> {
        let mut a = [0u8; N];
        a.copy_from_slice(self.take(N)?);
        Ok(a)
    }

    /// One byte.
    pub fn u8(&mut self) -> Result<u8, WireError> {
        Ok(self.take(1)?[0])
    }

    /// A boolean (0 or 1; anything else is an error).
    pub fn bool(&mut self) -> Result<bool, WireError> {
        match self.u8()? {
            0 => Ok(false),
            1 => Ok(true),
            v => Err(WireError(format!("boolean byte {v}"))),
        }
    }

    /// A 16-bit integer.
    pub fn i16(&mut self) -> Result<i16, WireError> {
        Ok(i16::from_le_bytes(self.arr()?))
    }

    /// A UTF-16 code unit.
    pub fn u16(&mut self) -> Result<u16, WireError> {
        Ok(u16::from_le_bytes(self.arr()?))
    }

    /// A 32-bit integer.
    pub fn i32(&mut self) -> Result<i32, WireError> {
        Ok(i32::from_le_bytes(self.arr()?))
    }

    /// A 64-bit integer.
    pub fn i64(&mut self) -> Result<i64, WireError> {
        Ok(i64::from_le_bytes(self.arr()?))
    }

    /// A non-negative count whose items (at least `min_item` bytes each) fit.
    pub fn count(&mut self, min_item: usize) -> Result<usize, WireError> {
        let n = self.i32()?;
        let n = usize::try_from(n).map_err(|_| WireError(format!("negative count {n}")))?;
        if n.saturating_mul(min_item) > self.remaining() {
            return Err(WireError(format!("count {n} exceeds the payload")));
        }
        Ok(n)
    }

    /// `n` raw bytes.
    pub fn bytes(&mut self, n: usize) -> Result<&'a [u8], WireError> {
        self.take(n)
    }

    /// The rest of the payload.
    pub fn rest(&mut self) -> &'a [u8] {
        let s = &self.b[self.pos..];
        self.pos = self.b.len();
        s
    }

    /// A nullable Java string.
    pub fn java_opt(&mut self) -> Result<Option<JavaString>, WireError> {
        let n = self.i32()?;
        if n == -1 {
            return Ok(None);
        }
        let n = usize::try_from(n).map_err(|_| WireError(format!("string length {n}")))?;
        match self.u8()? {
            0 => Ok(Some(JavaString(
                self.take(n)?.iter().map(|&b| u16::from(b)).collect(),
            ))),
            1 => {
                let raw = self.take(
                    n.checked_mul(2)
                        .ok_or_else(|| WireError("string too long".into()))?,
                )?;
                Ok(Some(JavaString(
                    raw.as_chunks::<2>()
                        .0
                        .iter()
                        .map(|c| u16::from_le_bytes(*c))
                        .collect(),
                )))
            }
            c => Err(WireError(format!("string coder {c}"))),
        }
    }

    /// A Java string that may not be null.
    pub fn java(&mut self) -> Result<JavaString, WireError> {
        self.java_opt()?
            .ok_or_else(|| WireError("null string where a value is required".into()))
    }

    /// A nullable Java string as Rust text (lossy).
    pub fn str_opt(&mut self) -> Result<Option<String>, WireError> {
        Ok(self.java_opt()?.map(|s| s.to_string_lossy()))
    }

    /// A Java string as Rust text (lossy); null is an error.
    pub fn str(&mut self) -> Result<String, WireError> {
        Ok(self.java()?.to_string_lossy())
    }

    /// Fails unless every byte was read.
    pub fn end(&self) -> Result<(), WireError> {
        if self.remaining() == 0 {
            Ok(())
        } else {
            Err(WireError(format!(
                "{} trailing response bytes",
                self.remaining()
            )))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strings_round_trip_latin1_utf16_and_null() {
        let mut w = Writer::new();
        w.str("abc\u{e9}").unwrap();
        w.str("\u{4e2d}x").unwrap();
        w.java_units(&[0xD800, 0x41]).unwrap();
        w.str_opt(None).unwrap();
        let b = w.take();
        let mut r = Reader::new(&b);
        assert_eq!(r.str().unwrap(), "abc\u{e9}");
        assert_eq!(r.str().unwrap(), "\u{4e2d}x");
        assert_eq!(r.java().unwrap().units(), &[0xD800, 0x41]);
        assert_eq!(r.java_opt().unwrap(), None);
        r.end().unwrap();
        // Latin-1 coder for the first string, UTF-16 for the second
        assert_eq!(b[4], 0);
        assert_eq!(b[4 + 1 + 4 + 4], 1);
    }

    #[test]
    fn truncation_and_bad_values_are_errors() {
        assert!(Reader::new(&[1, 0, 0]).i32().is_err());
        assert!(Reader::new(&[2]).bool().is_err());
        assert!(Reader::new(&(-2i32).to_le_bytes()).java_opt().is_err());
        let mut w = Writer::new();
        w.i32(5).u8(0).bytes(b"ab");
        assert!(Reader::new(w.as_bytes()).java().is_err());
        let mut w = Writer::new();
        w.i32(1).u8(7).bytes(b"a");
        assert!(Reader::new(w.as_bytes()).java().is_err());
        assert!(Reader::new(&1_000_000i32.to_le_bytes()).count(1).is_err());
        assert!(Reader::new(&[0]).end().is_err());
    }

    #[test]
    fn request_length_field() {
        let mut w = Writer::request();
        w.i32(7).u8(1);
        let b = w.finish_request().unwrap().to_vec();
        assert_eq!(&b[..4], &5u32.to_le_bytes());
        w.reset_request();
        assert_eq!(w.finish_request().unwrap(), &[0, 0, 0, 0]);
    }
}
