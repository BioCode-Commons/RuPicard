//! Character buffering for HTSJDK metrics tables written to memory.
use std::io;

const BUFFER_UNITS: usize = 8192;

/// A Java BufferedWriter will already have sent full blocks to the caller
/// when a field fails validation. Its count is in UTF-16 code units.
/// An incomplete surrogate at the end of StringWriter becomes '?' when the
/// caller encodes the visible result with Java's UTF-8 CharsetEncoder.
fn keep_complete_blocks(bytes: &mut Vec<u8>, start: usize) {
    let Ok(text) = std::str::from_utf8(&bytes[start..]) else {
        return;
    };
    let mut units = 0;
    let mut keep = start;
    let mut split = false;
    for (offset, c) in text.char_indices() {
        units += c.len_utf16();
        if units >= BUFFER_UNITS {
            units -= BUFFER_UNITS;
            split = units != 0;
            keep = start + offset + if split { 0 } else { c.len_utf8() };
        }
    }
    bytes.truncate(keep);
    if split {
        bytes.push(b'?');
    }
}

/// Retain the original error and the caller's pre-existing content. This
/// adapter applies only to in-memory table writes, before histogram output.
pub fn write_table(
    bytes: &mut Vec<u8>,
    write: impl FnOnce(&mut Vec<u8>) -> io::Result<()>,
) -> io::Result<()> {
    let start = bytes.len();
    let result = write(bytes);
    if let Err(e) = &result
        && e.kind() == io::ErrorKind::InvalidData
        && e.to_string()
            .starts_with("Supplied String contains illegal character ")
    {
        keep_complete_blocks(bytes, start);
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn validation_discards_unflushed_units_only() {
        for (input, expected) in [
            ("a".repeat(8191), String::new()),
            ("a".repeat(8193), "a".repeat(8192)),
            ("\u{96ea}".repeat(10500), "\u{96ea}".repeat(8192)),
            ("a".repeat(8191) + "\u{1f600}", "a".repeat(8191) + "?"),
            ("\u{1f600}".repeat(8193), "\u{1f600}".repeat(8192)),
        ] {
            let mut out = b"prior".to_vec();
            let err = write_table(&mut out, |bytes| {
                bytes.extend_from_slice(input.as_bytes());
                Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "Supplied String contains illegal character '\t'.",
                ))
            })
            .unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidData);
            assert_eq!(out, format!("prior{expected}").as_bytes());
        }
    }
}
