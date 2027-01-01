//! UTF-16 Java string representation preserving unpaired surrogates.

use std::fmt;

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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn preserves_utf16_code_units_and_unpaired_surrogates() {
        let plain = JavaString::of("abc\u{e9}\u{4e2d}");
        assert_eq!(plain.len(), 5);
        assert!(!plain.is_empty());
        assert!(plain.eq_str("abc\u{e9}\u{4e2d}"));
        assert_eq!(
            plain.to_string_exact().as_deref(),
            Some("abc\u{e9}\u{4e2d}")
        );

        let unpaired = JavaString(vec![0xD800, 0x0041]);
        assert_eq!(unpaired.units(), &[0xD800, 0x0041]);
        assert_eq!(unpaired.to_string_exact(), None);
        assert_eq!(unpaired.to_string_lossy(), "\u{FFFD}A");
    }
}
