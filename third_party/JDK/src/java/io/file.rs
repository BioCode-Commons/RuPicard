//! Linux File path spelling used by the Picard reference arguments.
use std::{io, path::Path};

/// Unix File(String) normalizes separators and leaves dot components untouched.
pub fn file_name(s: &str) -> String {
    let mut name = String::with_capacity(s.len());
    for c in s.chars() {
        if c != '/' || !name.ends_with('/') {
            name.push(c);
        }
    }
    if name.len() > 1 && name.ends_with('/') {
        name.pop();
    }
    name
}

pub fn absolute(file: &Path) -> io::Result<String> {
    let path = if file.is_absolute() {
        file.to_owned()
    } else {
        std::env::current_dir()?.join(file)
    };
    Ok(file_name(&path.to_string_lossy()))
}

/// File.toURI().toString() produces file:/... and keeps valid non-ASCII characters.
pub fn file_uri(file: &Path) -> io::Result<String> {
    let path = absolute(file)?;
    let mut uri = String::from("file:");
    const HEX: &[u8] = b"0123456789ABCDEF";
    for c in path.chars() {
        if c.is_ascii_alphanumeric()
            || "-_.!~*'();/:@&=+$,".contains(c)
            || !c.is_ascii() && !c.is_control() && !c.is_whitespace()
        {
            uri.push(c);
        } else {
            for byte in c.encode_utf8(&mut [0; 4]).bytes() {
                uri.push('%');
                uri.push(HEX[usize::from(byte >> 4)] as char);
                uri.push(HEX[usize::from(byte & 15)] as char);
            }
        }
    }
    if !uri.ends_with('/') && Path::new(&path).is_dir() {
        uri.push('/');
    }
    Ok(uri)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn unix_file_constructor_removes_only_separators() {
        assert_eq!(file_name("///"), "/");
        assert_eq!(file_name("foo//.././//"), "foo/../.");
        assert_eq!(file_name("gs://bucket/a//"), "gs:/bucket/a");
    }
    #[test]
    fn file_uri_uses_one_slash_and_preserves_unicode() {
        assert_eq!(file_uri(Path::new("/")).unwrap(), "file:/");
        assert_eq!(
            file_uri(Path::new("/A/./x #é?%[n]")).unwrap(),
            "file:/A/./x%20%23é%3F%25%5Bn%5D"
        );
    }
}
