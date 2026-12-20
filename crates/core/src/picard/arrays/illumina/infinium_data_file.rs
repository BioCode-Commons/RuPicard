//! Port of `picard/arrays/illumina/InfiniumDataFile.java` (owner: T32A).

//! Picard's little-endian binary fields. A short string has a different
//! diagnostic from a missing length byte or an incomplete fixed-size field.
use crate::helpers::hts_records::exception;
use crate::picard::picard_exception::picard_exception_from;
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{bytes, runtime};
use std::{fs::File, io::Read};

pub(in crate::picard::arrays) const PICARD: &str = "picard.PicardException";
pub(in crate::picard::arrays) const IO: &str = "java.io.IOException";

pub(in crate::picard::arrays) enum Error {
    Eof,
    Message(&'static str, String),
    Format(&'static str, &'static str, Vec<Value>),
    BadInt(String),
    Bounds(i32, usize),
}
pub(in crate::picard::arrays) type Parsed<T> = Result<T, Error>;

impl Error {
    pub fn number(class: &'static str, pattern: &'static str, n: i32) -> Self {
        Self::Format(class, pattern, vec![Value::Int(n)])
    }
    pub fn fault<T: Transport>(self, ch: &mut Channel<T>) -> Fault {
        match self {
            Self::Eof => exception(ch, "java.io.EOFException", None),
            Self::Message(class, msg) => exception(ch, class, Some(msg)),
            Self::Format(class, pattern, args) => match runtime::format(ch, pattern, &args) {
                Ok(msg) => exception(ch, class, Some(msg.to_string_lossy())),
                Err(e) => e,
            },
            Self::BadInt(s) => {
                runtime::parse_number(ch, runtime::Number::Integer, &JavaString::of(&s))
                    .err()
                    .unwrap_or_else(|| Fault::Internal("unexpected integer accepted".into()))
            }
            Self::Bounds(i, n) => Self::Format(
                "java.lang.ArrayIndexOutOfBoundsException",
                "Index %d out of bounds for length %d",
                vec![Value::Int(i), Value::Int(n as i32)],
            )
            .fault(ch),
        }
    }
}

pub(in crate::picard::arrays) fn read<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
) -> Result<Vec<u8>, Fault> {
    let mut f = File::open(path.to_string_lossy())
        .map_err(|_| bytes::stream_open_error(ch, path, false))?;
    let mut data = vec![];
    f.read_to_end(&mut data)
        .map_err(|e| Fault::Internal(format!("binary read failed: {e}")))?;
    Ok(data)
}

pub(in crate::picard::arrays) fn wrap_io<T: Transport, U>(
    ch: &mut Channel<T>,
    path: &JavaString,
    what: &str,
    result: Result<U, Fault>,
) -> Result<U, Fault> {
    match result {
        Err(Fault::Thrown(e)) if runtime::token_instanceof(ch, e.id, IO)? => {
            let name = runtime::file_absolute_path(ch, path)?.to_string_lossy();
            Err(picard_exception_from(
                ch,
                &JavaString::of(&format!("Error {what} file '{name}'")),
                &e,
            ))
        }
        result => result,
    }
}

pub(in crate::picard::arrays) struct Input<'a>(pub &'a [u8]);

impl<'a> Input<'a> {
    pub fn take(&mut self, n: usize) -> Parsed<&'a [u8]> {
        let (bytes, rest) = self.0.split_at_checked(n).ok_or(Error::Eof)?;
        self.0 = rest;
        Ok(bytes)
    }
    pub fn skip(&mut self, n: i32) {
        self.0 = &self.0[(n.max(0) as usize).min(self.0.len())..];
    }
    pub fn byte(&mut self) -> Parsed<i32> {
        Ok(self.take(1)?[0] as i8 as i32)
    }
    pub fn int(&mut self) -> Parsed<i32> {
        Ok(i32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }
    pub fn float(&mut self) -> Parsed<f32> {
        Ok(f32::from_bits(self.int()? as u32))
    }
    pub fn count(&mut self) -> Parsed<usize> {
        let n = self.int()?;
        usize::try_from(n)
            .map_err(|_| Error::number("java.lang.NegativeArraySizeException", "%d", n))
    }
    pub fn string(&mut self) -> Parsed<String> {
        let mut length = 0i32;
        let mut shift = 0;
        loop {
            let part = self.byte()?;
            length = length.wrapping_add((part & 127).wrapping_shl(shift));
            if part >= 0 {
                break;
            }
            shift += 7;
        }
        if length < 0 {
            return Err(Error::number(
                "java.lang.NegativeArraySizeException",
                "%d",
                length,
            ));
        }
        let n = self.0.len();
        if n < length as usize {
            return Err(Error::Format(
                IO,
                "Did not fully read string. Read %d out of %d.",
                vec![
                    Value::Int(if n == 0 { -1 } else { n as i32 }),
                    Value::Int(length),
                ],
            ));
        }
        // InfiniumDataFile.byteArrayToCharArray casts each signed byte to char.
        Ok(self
            .take(length as usize)?
            .iter()
            .map(|&b| char::from_u32(b as i8 as u16 as u32).unwrap())
            .collect())
    }
    pub fn strings(&mut self, n: usize) -> Parsed<()> {
        for _ in 0..n {
            self.string()?;
        }
        Ok(())
    }
}
