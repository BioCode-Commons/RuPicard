//! Java 17 String.toUpperCase for the fixed en_US locale, retaining UTF-16 units.

use super::j_str::JStr;

// Generated exception ranges from black-box observations of Java 17
// String.toUpperCase(Locale.US) and Rust 1.100.1 char::to_uppercase.
// The 116 code points below acquired uppercase mappings after Java 17's
// Unicode version. All 1,485 nonidentity Java mappings, including expansions,
// agree with Rust. Recheck the complete domain when updating the toolchain.
fn unchanged_in_java(c: char) -> bool {
    matches!(c as u32, 0x019b | 0x0264 | 0x0277 | 0x027c | 0x1c8a | 0x2c5f | 0xa7c1 | 0xa7cd | 0xa7cf | 0xa7d1 | 0xa7d3 | 0xa7d5 | 0xa7d7 | 0xa7d9 | 0xa7db | 0xab4b..=0xab4c | 0x10597..=0x105a1 | 0x105a3..=0x105b1 | 0x105b3..=0x105b9 | 0x105bb..=0x105bc | 0x10d70..=0x10d85 | 0x16ebb..=0x16ed3 | 0x1df41 | 0x1df49 | 0x1df4b | 0x1df4e | 0x1df52 | 0x1df69 | 0x1df6b | 0x1df6d | 0x1df6f | 0x1df73 | 0x1df75 | 0x1df77 | 0x1df79 | 0x1df7b | 0x1df7d | 0x1df7f | 0x1df95)
}

impl JStr {
    #[allow(non_snake_case)]
    pub fn toUpperCase_en_US(&self) -> Self {
        if let Some(ascii) = self.toUpperCase_ascii() {
            return ascii;
        }
        let mut units = Vec::with_capacity(self.as_units().len());
        let mut buf = [0; 2];
        for scalar in char::decode_utf16(self.as_units().iter().copied()) {
            match scalar {
                Err(e) => units.push(e.unpaired_surrogate()),
                Ok(c) if unchanged_in_java(c) => units.extend_from_slice(c.encode_utf16(&mut buf)),
                Ok(c) => {
                    for u in c.to_uppercase() {
                        units.extend_from_slice(u.encode_utf16(&mut buf));
                    }
                }
            }
        }
        Self::from_units(units)
    }
}

#[cfg(test)]
mod tests {
    use super::JStr;

    #[test]
    fn preserves_the_fixed_locale_and_unicode_version() {
        let text = JStr::from("abßﬃiı\u{019b}\u{10597}");
        assert_eq!(
            text.toUpperCase_en_US(),
            JStr::from("ABSSFFIII\u{019b}\u{10597}")
        );
    }

    #[test]
    fn isolated_surrogates_and_supplementary_letters() {
        let value = JStr::from_slice(&[0xd800, 0x61, 0xd801, 0xdc28, 0xdc00]);
        assert_eq!(
            value.toUpperCase_en_US().as_units(),
            [0xd800, 0x41, 0xd801, 0xdc00, 0xdc00]
        );
    }
}
