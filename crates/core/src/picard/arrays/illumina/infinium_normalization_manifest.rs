//! Port of picard.arrays.illumina.InfiniumNormalizationManifest.
#![allow(non_snake_case)]

use crate::picard::cmdline::command_line_program::NativeResult;
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{
    borrow::Cow,
    collections::BTreeSet,
    fmt,
    fs::File,
    io::{self, BufRead, BufReader},
    path::Path,
};

pub struct InfiniumNormalizationManifest {
    positions: Vec<i64>,
    chromosomes: Vec<i8>,
    normIds: Vec<i32>,
    allNormIds: Vec<i32>,
}

impl InfiniumNormalizationManifest {
    pub fn new(file: impl AsRef<Path>) -> NativeResult<Self> {
        Self::parse(file.as_ref())
    }

    fn parse(path: &Path) -> NativeResult<Self> {
        // LineNumberReader.skip(Long.MAX_VALUE) counts an unterminated
        // final row as well as CR, LF and CRLF line endings.
        let mut count = -1i32;
        lines(path, |_| {
            count = count.wrapping_add(1);
            Ok(())
        })?;
        if count < 0 {
            return Err(format!("java.lang.NegativeArraySizeException: {count}").into());
        }
        let n = count as usize;
        let mut normIds = Vec::with_capacity(n);
        let mut positions = Vec::with_capacity(n);
        let mut chromosomes = Vec::with_capacity(n);
        let mut ids = BTreeSet::new();
        let mut header = false;
        lines(path, |line| {
            if !header {
                header = true;
                return Ok(());
            }
            let text = decode(line);
            let mut fields = text.split(',').collect::<Vec<_>>();
            if !text.is_empty() {
                while fields.last() == Some(&"") {
                    fields.pop();
                }
            }
            let Some(id) = fields.get(8) else {
                return Err(bounds(8, fields.len()).into());
            };
            // Picard parses the normalization ID before the chromosome
            // and position. These failures take precedence over later ones.
            let id = parseInt(&JStr::from(trim(id)))?;
            ids.insert(id);
            if normIds.len() >= n {
                return Err(bounds(normIds.len(), n).into());
            }
            normIds.push(id);
            let chrom = match trim(fields[2]) {
                "X" | "XY" => 23,
                "Y" => 24,
                "MT" => 25,
                value => value.parse::<i8>().ok()
                    .filter(|v| (0..=22).contains(v) && v.to_string() == value)
                    .ok_or("java.lang.NullPointerException: Cannot invoke \"java.lang.Byte.byteValue()\" because \"chromByte\" is null")?,
            };
            chromosomes.push(chrom);
            positions.push(parse_long(trim(fields[3]))?);
            Ok(())
        })?;
        // The first read of a data row is unconditional after the header.
        if header && normIds.is_empty() {
            return Err(
                "java.lang.NullPointerException: Cannot invoke \"String.split(String)\" because \"line\" is null".into()
            );
        }
        normIds.resize(n, 0);
        positions.resize(n, 0);
        chromosomes.resize(n, 0);
        Ok(Self {
            positions,
            chromosomes,
            normIds,
            allNormIds: ids.into_iter().collect(),
        })
    }

    pub fn getAllNormIds(&self) -> &[i32] {
        &self.allNormIds
    }

    pub fn getNormIds(&self) -> &[i32] {
        &self.normIds
    }

    pub fn getChromosomes(&self) -> &[i8] {
        &self.chromosomes
    }

    pub fn getPositions(&self) -> &[i64] {
        &self.positions
    }
}

fn trim(text: &str) -> &str {
    text.trim_matches(|c: char| c <= ' ')
}

fn parse_long(text: &str) -> NativeResult<i64> {
    if let Ok(value) = text.parse::<i64>() {
        return Ok(value);
    }
    // Long.parseLong uses Character.digit on Java char values, accepting
    // non-ASCII decimal digits but not surrogate pairs.
    let bad = || format!("java.lang.NumberFormatException: For input string: \"{text}\"");
    if text.is_ascii() {
        return Err(bad().into());
    }
    let mut decimal = String::with_capacity(text.len());
    for (i, ch) in text.chars().enumerate() {
        if i == 0 && matches!(ch, '+' | '-') {
            decimal.push(ch);
        } else {
            let digit = parseInt(&JStr::from(ch.to_string())).map_err(|_| bad())?;
            decimal.push((b'0' + digit as u8) as char);
        }
    }
    Ok(decimal.parse::<i64>().map_err(|_| bad())?)
}

fn bounds(index: usize, size: usize) -> String {
    format!(
        "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {size}"
    )
}

#[derive(Debug)]
struct ManifestIo(io::Error);

impl fmt::Display for ManifestIo {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("picard.PicardException: Error parsing Infinium normalization manifest")
    }
}
impl std::error::Error for ManifestIo {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        Some(&self.0)
    }
}

fn lines(path: &Path, mut accept: impl FnMut(&[u8]) -> NativeResult<()>) -> NativeResult<()> {
    let opening = |e: io::Error| {
        let description = e.to_string();
        let reason = description
            .split(" (os error ")
            .next()
            .unwrap_or(&description);
        ManifestIo(io::Error::other(format!(
            "java.io.FileNotFoundException: {} ({reason})",
            path.display()
        )))
    };
    let file = File::open(path).map_err(opening)?;
    if file.metadata().map_err(opening)?.is_dir() {
        return Err(opening(io::Error::other("Is a directory")).into());
    }
    let mut input = BufReader::new(file);
    let mut row = Vec::new();
    let mut after_cr = false;
    loop {
        let block = input
            .fill_buf()
            .map_err(|e| ManifestIo(io::Error::other(format!("java.io.IOException: {e}"))))?;
        if block.is_empty() {
            if !row.is_empty() {
                accept(&row)?;
            }
            return Ok(());
        }
        for &b in block {
            if after_cr && b == b'\n' {
                after_cr = false;
                continue;
            }
            after_cr = b == b'\r';
            if after_cr || b == b'\n' {
                accept(&row)?;
                row.clear();
            } else {
                row.push(b);
            }
        }
        let n = block.len();
        input.consume(n);
    }
}

fn decode(mut bytes: &[u8]) -> Cow<'_, str> {
    if let Ok(text) = std::str::from_utf8(bytes) {
        return Cow::Borrowed(text);
    }
    // FileReader replaces a UTF-8 encoded surrogate as one malformed unit.
    let mut text = String::new();
    while let Some(p) = bytes
        .windows(2)
        .position(|pair| matches!(pair, [0xed, 0xa0..=0xbf]))
    {
        text.push_str(&String::from_utf8_lossy(&bytes[..p]));
        text.push('\u{fffd}');
        let size = if matches!(bytes.get(p + 2), Some(0x80..=0xbf)) {
            3
        } else {
            2
        };
        bytes = &bytes[p + size..];
    }
    text.push_str(&String::from_utf8_lossy(bytes));
    Cow::Owned(text)
}
