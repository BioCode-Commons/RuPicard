//! Port of picard.arrays.illumina.InfiniumDataFile.
#![allow(non_snake_case)]

use super::infinium_file_toc::InfiniumFileTOC;
use crate::helpers::{exceptions, jvm_heap};
use crate::picard::cmdline::command_line_program::NativeResult;
use std::io::{self, Cursor, Read, Write};

pub struct InfiniumDataFile {
    stream: Option<Box<dyn Read>>,
    cached: bool,
    identifier: Option<String>,
    number_of_entries: i32,
    file_version: i32,
}

fn io_error(e: io::Error) -> Box<dyn std::error::Error> {
    if e.kind() == io::ErrorKind::UnexpectedEof {
        exceptions::without_message("java.io.EOFException").into()
    } else {
        exceptions::error("java.io.IOException", e.to_string()).into()
    }
}

impl InfiniumDataFile {
    pub const MAX_UNSIGNED_SHORT: i32 = 65535;

    pub fn new(mut stream: impl Read + 'static, cache_stream: bool) -> NativeResult<Self> {
        let input: Box<dyn Read> = if cache_stream {
            Box::new(Cursor::new(Self::readStreamIntoByteArray(&mut stream)?))
        } else {
            Box::new(stream)
        };
        Ok(Self {
            stream: Some(input),
            cached: cache_stream,
            identifier: None,
            number_of_entries: 0,
            file_version: 0,
        })
    }

    fn input(&mut self) -> NativeResult<&mut (dyn Read + 'static)> {
        self.stream
            .as_deref_mut()
            .ok_or_else(|| exceptions::error("java.io.IOException", "Stream Closed").into())
    }

    fn fixed<const N: usize>(&mut self) -> NativeResult<[u8; N]> {
        let mut bytes = [0; N];
        self.input()?.read_exact(&mut bytes).map_err(io_error)?;
        Ok(bytes)
    }

    pub fn parseString(&mut self) -> NativeResult<String> {
        let mut length = 0i32;
        let mut shift = 0u32;
        loop {
            let part = self.parseByte()?;
            length = length.wrapping_add(i32::from(part & 0x7f).wrapping_shl(shift));
            if part >= 0 {
                break;
            }
            shift = shift.wrapping_add(7);
        }
        if length == 0 {
            return Ok(String::new());
        }
        let mut bytes = vec![0; jvm_heap::array_length(length, 1)?];
        // This is one DataInputStream.read, not readFully. In particular, a
        // short positive read is a failure even if more bytes are available.
        let count = self.input()?.read(&mut bytes).map_err(io_error)?;
        if count != bytes.len() {
            let read = if count == 0 { -1 } else { count as i32 };
            return Err(exceptions::error(
                "java.io.IOException",
                format!("Did not fully read string. Read {read} out of {length}."),
            )
            .into());
        }
        Ok(String::from_utf16(&Self::byteArrayToCharArray(&bytes))?)
    }

    pub fn byteArrayToCharArray(bytes: &[u8]) -> Vec<u16> {
        bytes.iter().map(|&b| b as i8 as u16).collect()
    }

    pub fn parseByteArray(&mut self, toc: &InfiniumFileTOC) -> NativeResult<Vec<u8>> {
        let n = jvm_heap::array_length(self.parseIntAt(toc)?, 1)?;
        let mut values = Vec::with_capacity(n.min(8192));
        for _ in 0..n {
            values.push(self.parseByte()? as u8);
        }
        Ok(values)
    }

    pub fn parseByteArrayAsInts(&mut self, count: i32) -> NativeResult<Vec<i32>> {
        let n = jvm_heap::array_length(count, 1)?;
        let mut values = Vec::with_capacity(n.min(8192));
        for _ in 0..n {
            values.push(i32::from(self.parseByte()?));
        }
        Ok(values)
    }

    pub fn byteArrayToInt(bytes: &[u8]) -> NativeResult<i32> {
        // The Java expression accesses index 1 first, including for length zero.
        if bytes.len() < 2 {
            return Err(exceptions::error(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!("Index 1 out of bounds for length {}", bytes.len()),
            )
            .into());
        }
        Ok(i32::from(u16::from_le_bytes([bytes[0], bytes[1]])))
    }

    pub fn shortToByteArray(value: i16) -> [u8; 2] {
        value.to_le_bytes()
    }

    pub fn byteArrayToFloat(bytes: &[u8]) -> NativeResult<f32> {
        let Some((value, _)) = bytes.split_first_chunk::<4>() else {
            let n = bytes.len();
            return Err(exceptions::error(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!("Index {n} out of bounds for length {n}"),
            )
            .into());
        };
        Ok(f32::from_le_bytes(*value))
    }

    pub fn floatToByteArray(value: f32) -> [u8; 4] {
        // Float.floatToIntBits canonicalizes every NaN on output only.
        let bits = if value.is_nan() {
            0x7fc0_0000
        } else {
            value.to_bits()
        };
        bits.to_le_bytes()
    }

    pub fn parseFloat(&mut self) -> NativeResult<f32> {
        Self::byteArrayToFloat(&self.fixed::<4>()?)
    }

    pub fn writeUnsignedShort(output: &mut impl Write, value: i32) -> NativeResult<()> {
        if !(0..=Self::MAX_UNSIGNED_SHORT).contains(&value) {
            return Err(exceptions::error(
                "picard.PicardException",
                format!("Value {value} is out of range for a unsigned short"),
            )
            .into());
        }
        output
            .write_all(&Self::shortToByteArray(value as i16))
            .map_err(io_error)
    }

    pub fn writeFloat(output: &mut impl Write, value: f32) -> NativeResult<()> {
        output
            .write_all(&Self::floatToByteArray(value))
            .map_err(io_error)
    }

    pub fn parseFloatAt(&mut self, toc: &InfiniumFileTOC) -> NativeResult<f32> {
        self.skipBytes(toc.getOffset())?;
        self.parseFloat()
    }

    pub fn parseUnsignedShortArray(&mut self, toc: &InfiniumFileTOC) -> NativeResult<Vec<i32>> {
        let n = jvm_heap::array_length(self.parseIntAt(toc)?, 1)?;
        let mut values = Vec::with_capacity(n.min(8192));
        for _ in 0..n {
            values.push(self.parseShort()?);
        }
        Ok(values)
    }

    pub fn parseShortAt(&mut self, toc: &InfiniumFileTOC) -> NativeResult<i32> {
        self.skipBytes(toc.getOffset())?;
        self.parseShort()
    }

    pub fn parseShort(&mut self) -> NativeResult<i32> {
        Self::byteArrayToInt(&self.fixed::<2>()?)
    }

    pub fn parseIntAt(&mut self, toc: &InfiniumFileTOC) -> NativeResult<i32> {
        self.skipBytes(toc.getOffset())?;
        self.parseInt()
    }

    pub fn parseStringAt(&mut self, toc: &InfiniumFileTOC) -> NativeResult<String> {
        self.skipBytes(toc.getOffset())?;
        self.parseString()
    }

    pub fn parseFloatArray(&mut self, toc: &InfiniumFileTOC) -> NativeResult<Vec<f32>> {
        let n = jvm_heap::array_length(self.parseIntAt(toc)?, 1)?;
        let mut values = Vec::with_capacity(n.min(8192));
        for _ in 0..n {
            values.push(self.parseFloat()?);
        }
        Ok(values)
    }

    fn readStreamIntoByteArray(stream: &mut impl Read) -> NativeResult<Vec<u8>> {
        let mut data = Vec::new();
        stream.read_to_end(&mut data).map_err(io_error)?;
        Ok(data)
    }

    pub fn getIdentifier(&self) -> Option<&str> {
        self.identifier.as_deref()
    }

    pub fn setIdentifier(&mut self, identifier: Option<String>) {
        self.identifier = identifier;
    }

    fn getNumberOfEntries(&self) -> i32 {
        self.number_of_entries
    }

    pub fn setNumberOfEntries(&mut self, count: i32) {
        self.number_of_entries = count;
    }

    pub fn getFileVersion(&self) -> i32 {
        self.file_version
    }

    pub fn setFileVersion(&mut self, version: i32) {
        self.file_version = version;
    }

    pub fn getTableOfContents(&mut self) -> NativeResult<Vec<InfiniumFileTOC>> {
        let n = jvm_heap::array_length(self.getNumberOfEntries(), 1)?;
        let mut entries = Vec::with_capacity(n.min(8192));
        // Preserve the stream order, including duplicates and decreasing offsets.
        for _ in 0..n {
            let mut toc = InfiniumFileTOC::default();
            toc.setTableOfContentsId(self.parseShort()? as i16);
            toc.setOffset(self.parseInt()?);
            entries.push(toc);
        }
        Ok(entries)
    }

    pub fn parseInt(&mut self) -> NativeResult<i32> {
        Ok(i32::from_le_bytes(self.fixed()?))
    }

    pub fn parseByte(&mut self) -> NativeResult<i8> {
        Ok(self.fixed::<1>()?[0] as i8)
    }

    pub fn skipFloats(&mut self, count: i32) -> NativeResult<()> {
        self.skipBytes(count.wrapping_mul(4))?;
        Ok(())
    }

    pub fn skipFloat(&mut self) -> NativeResult<()> {
        self.skipFloats(1)
    }

    pub fn skipBoolean(&mut self) -> NativeResult<()> {
        self.skipBytes(1)?;
        Ok(())
    }

    pub fn skipString(&mut self) -> NativeResult<()> {
        // This operation uses only the first signed byte, unlike parseString().
        let length = self.parseByte()?;
        self.skipBytes(i32::from(length))?;
        Ok(())
    }

    pub fn skipBytes(&mut self, count: i32) -> NativeResult<i32> {
        let mut skipped = 0;
        let mut scratch = [0; 8192];
        while skipped < count {
            let size = ((count - skipped) as usize).min(scratch.len());
            let n = self.input()?.read(&mut scratch[..size]).map_err(io_error)?;
            if n == 0 {
                break;
            }
            skipped += n as i32;
        }
        Ok(skipped)
    }

    pub fn close(&mut self) -> NativeResult<()> {
        // Closing a ByteArrayInputStream leaves it usable.
        if !self.cached {
            self.stream.take();
        }
        Ok(())
    }
}
