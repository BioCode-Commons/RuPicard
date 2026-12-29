//! Loading Java property resources from byte streams.
//!
//! Byte input is Latin-1. Escape conversion happens after splitting the
//! logical line, so escaped spaces and separators remain part of a key.
#![allow(non_snake_case)]

use crate::java::lang::j_str::JStr;
use std::collections::BTreeMap;
use std::io::{self, BufRead, BufReader, Read};

#[derive(Debug)]
pub enum LoadError {
    Io(io::Error),
    MalformedUnicode,
}

impl From<io::Error> for LoadError {
    fn from(value: io::Error) -> Self {
        Self::Io(value)
    }
}

#[derive(Debug, Default, Clone, Eq, PartialEq)]
pub struct Properties {
    values: BTreeMap<JStr, JStr>,
}

impl Properties {
    pub fn new() -> Self {
        Self::default()
    }

    /// Merge entries into this table. Earlier entries survive a later error.
    pub fn load(&mut self, source: impl Read) -> Result<(), LoadError> {
        let mut reader = BufReader::with_capacity(8192, source);
        let mut line = Vec::new();
        while logical_line(&mut reader, &mut line)? {
            let (key, value) = split(&line);
            self.values.insert(decode(key)?, decode(value)?);
        }
        Ok(())
    }

    /// Add a decoded key and value without applying properties-file escaping.
    pub fn setProperty(&mut self, key: JStr, value: JStr) -> Option<JStr> {
        self.values.insert(key, value)
    }

    pub fn getProperty(&self, key: &JStr) -> Option<&JStr> {
        self.values.get(key)
    }
    pub fn len(&self) -> usize {
        self.values.len()
    }
    pub fn is_empty(&self) -> bool {
        self.values.is_empty()
    }
    /// Entries sorted by UTF-16 key. The properties API has no positional keys.
    pub fn entries(&self) -> impl Iterator<Item = (&JStr, &JStr)> {
        self.values.iter()
    }
}

fn space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | 0x0c)
}

fn logical_line(reader: &mut impl BufRead, line: &mut Vec<u8>) -> io::Result<bool> {
    line.clear();
    let mut leading = true;
    let mut comment = false;
    let mut escaped = false;
    let mut skip_lf = false;
    loop {
        let Some(&b) = reader.fill_buf()?.first() else {
            if line.is_empty() {
                return Ok(false);
            }
            if escaped {
                line.pop();
            }
            return Ok(true);
        };
        reader.consume(1);
        if skip_lf {
            skip_lf = false;
            if b == b'\n' {
                continue;
            }
        }
        if b == b'\n' || b == b'\r' {
            leading = true;
            comment = false;
            if line.is_empty() {
                continue;
            }
            // The byte reader performs lookahead even on a complete line.
            // A terminal escaped newline returns a possibly empty entry,
            // whereas a continuation followed by more bytes keeps reading.
            let eof = reader.fill_buf()?.is_empty();
            if !escaped {
                return Ok(true);
            }
            line.pop();
            escaped = false;
            if eof {
                return Ok(true);
            }
            skip_lf = b == b'\r';
        } else if !(comment || leading && space(b)) {
            leading = false;
            if line.is_empty() && matches!(b, b'!' | b'#') {
                comment = true;
            } else {
                line.push(b);
                escaped = b == b'\\' && !escaped;
            }
        }
    }
}

fn split(line: &[u8]) -> (&[u8], &[u8]) {
    let mut escaped = false;
    for (i, &b) in line.iter().enumerate() {
        if !escaped && (space(b) || matches!(b, b':' | b'=')) {
            let mut value = i;
            while value < line.len() && space(line[value]) {
                value += 1;
            }
            if matches!(line.get(value), Some(b':' | b'=')) {
                value += 1;
            }
            while value < line.len() && space(line[value]) {
                value += 1;
            }
            return (&line[..i], &line[value..]);
        }
        escaped = b == b'\\' && !escaped;
    }
    (line, &[])
}

fn decode(src: &[u8]) -> Result<JStr, LoadError> {
    let mut units = Vec::with_capacity(src.len());
    let mut bytes = src.iter().copied();
    while let Some(b) = bytes.next() {
        if b != b'\\' {
            units.push(u16::from(b));
            continue;
        }
        let Some(esc) = bytes.next() else {
            break;
        };
        units.push(match esc {
            b't' => 9,
            b'r' => 13,
            b'n' => 10,
            b'f' => 12,
            b'u' => {
                let mut unit = 0;
                for _ in 0..4 {
                    let digit = match bytes.next() {
                        Some(d @ b'0'..=b'9') => d - b'0',
                        Some(d @ b'a'..=b'f') => d - b'a' + 10,
                        Some(d @ b'A'..=b'F') => d - b'A' + 10,
                        _ => return Err(LoadError::MalformedUnicode),
                    };
                    unit = (unit << 4) | u16::from(digit);
                }
                unit
            }
            _ => u16::from(esc),
        });
    }
    Ok(JStr::from_units(units))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn separators_and_repeated_keys() {
        let mut p = Properties::new();
        p.load(&b" #empty\\\nx\\=y:b\nx\\=y \t:=a \n\\ k\\:ok= \x0c\\ \r"[..])
            .unwrap();
        assert_eq!(p.len(), 2);
        assert_eq!(p.getProperty(&"x=y".into()).unwrap(), "=a ");
        assert_eq!(p.getProperty(&" k:ok".into()).unwrap(), " ");
    }
    #[test]
    fn continuations_and_terminal_backslash() {
        for (input, n) in [
            (b"\\\n".as_slice(), 1),
            (b"\\\r\n", 0),
            (b"\\\n  ", 0),
            (b"\\\n!comment", 0),
            (b"\\", 1),
        ] {
            let mut p = Properties::new();
            p.load(input).unwrap();
            assert_eq!(p.len(), n);
        }
        let mut p = Properties::new();
        p.load(&b"x\\\r\n \x0c!y  =  z\\\n #\\\n q\\"[..]).unwrap();
        assert_eq!(p.getProperty(&"x!y".into()).unwrap(), "z#q");
    }
    #[test]
    fn latin1_unicode_and_partial_failure() {
        let mut p = Properties::new();
        assert!(matches!(
            p.load(&b"\x80=\\uD800\\u00fF\xff\\t\\0\nx=\\u3z99\nnext=2"[..]),
            Err(LoadError::MalformedUnicode)
        ));
        assert_eq!(p.len(), 1);
        assert_eq!(
            p.getProperty(&"\u{80}".into()).unwrap().as_units(),
            &[0xd800, 255, 255, 9, 48]
        );
    }
}
