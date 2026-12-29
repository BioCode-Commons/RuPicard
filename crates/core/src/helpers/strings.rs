//! Results of Java's strings that several commands need.

use crate::picard::util::graph_utils::map_order;
use rupicard_jdk::java::lang::j_str::JStr;
use std::{borrow::Cow, collections::HashSet};

/// What `String.getBytes(UTF_8)` and an `OutputStreamWriter` make of the text: '?' stands for each
/// unpaired surrogate.
pub fn encoded(text: &JStr) -> String {
    char::decode_utf16(text.as_units().iter().copied())
        .map(|c| c.unwrap_or('?'))
        .collect()
}

/// What `new String(bytes, UTF_8)` and an `InputStreamReader` make of the bytes. `from_utf8_lossy` gives
/// two or three replacement characters for an encoded surrogate, Java gives one.
pub fn decode_utf8(mut bytes: &[u8]) -> Cow<'_, str> {
    if let Ok(text) = std::str::from_utf8(bytes) {
        return Cow::Borrowed(text);
    }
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

/// The distinct values in the order in which a `HashSet` returns them.
pub fn hash_set_order(values: impl IntoIterator<Item = String>) -> Vec<String> {
    let mut seen = HashSet::new();
    let keys: Vec<_> = values
        .into_iter()
        .filter(|v| seen.insert(v.clone()))
        .collect();
    map_order(&keys)
        .into_iter()
        .map(|i| keys[i].clone())
        .collect()
}

#[cfg(test)]
mod tests {
    use super::decode_utf8;

    /// The expected numbers of replacement characters are those of Java 17.
    #[test]
    fn malformed_bytes_become_as_many_characters_as_in_java() {
        let cases: [(&[u8], &str); 9] = [
            (b"AC", "AC"),
            (b"\xc3\xa9A", "\u{e9}A"),
            (b"A\x80C", "A\u{fffd}C"),
            (b"\xff\xffC", "\u{fffd}\u{fffd}C"),
            (b"\xe2\x82A", "\u{fffd}A"),
            (b"\xed\xa0\x80A", "\u{fffd}A"),
            (b"\xed\xa0A", "\u{fffd}A"),
            (b"A\xed", "A\u{fffd}"),
            (b"\xe2\xed\xbf\xbf\x80", "\u{fffd}\u{fffd}\u{fffd}"),
        ];
        for (bytes, text) in cases {
            assert_eq!(decode_utf8(bytes), text, "{bytes:x?}");
        }
    }
}
