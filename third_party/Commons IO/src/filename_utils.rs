//! Apache Commons IO FilenameUtils operations used by Picard.

/// Remove only the extension after the last separator. Leading dots count.
/// The error is the message of an `IllegalArgumentException`.
pub fn remove_extension(name: Option<&str>) -> Result<Option<&str>, &'static str> {
    if name.is_some_and(|s| s.contains('\0')) {
        return Err(
            "Null character present in file/path name. There are no known legitimate \
             use cases for such data, but several injection attacks may use it",
        );
    }
    Ok(name.map(|s| match s.rsplit_once('.') {
        Some((stem, tail)) if !tail.contains(['/', '\\']) => stem,
        _ => s,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn remove_last_extension_only() {
        assert_eq!(remove_extension(None), Ok(None));
        assert!(remove_extension(Some("a\0.b")).is_err());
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
            assert_eq!(remove_extension(Some(s)), Ok(Some(expected)));
        }
    }
}
