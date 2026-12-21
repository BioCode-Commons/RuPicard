//! Apache Commons IO FilenameUtils operations used by Picard.

/// Remove only the extension after the last separator. Leading dots count.
pub fn remove_extension(name: Option<&str>) -> Option<&str> {
    name.map(|s| match s.rsplit_once('.') {
        Some((stem, tail)) if !tail.contains(['/', '\\']) => stem,
        _ => s,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn remove_last_extension_only() {
        assert_eq!(remove_extension(None), None);
        for (s, expected) in [
            ("", ""),
            ("chip", "chip"),
            ("a.b.csv", "a.b"),
            (".gtc", ""),
            ("a.", "a"),
            ("x.y/chip", "x.y/chip"),
            (r"x.y\chip", r"x.y\chip"),
            (r"x.y\chip.bpm", r"x.y\chip"),
            ("a/.b", "a/"),
            ("试验.一.csv", "试验.一"),
        ] {
            assert_eq!(remove_extension(Some(s)), Some(expected));
        }
    }
}
