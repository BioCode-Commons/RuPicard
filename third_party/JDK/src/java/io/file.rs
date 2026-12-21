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

/// Java's Unix File.createTempFile shortens the parts in UTF-16 units.
/// The reference filesystem on Sphere has a NAME_MAX of 255.
fn temporary_name(prefix: &str, number: u64, suffix: &str) -> String {
    let digits = number.to_string();
    let path = file_name(prefix);
    let base = path.rsplit('/').next().unwrap_or_default();
    let (mut p, mut r, mut s) = (
        base.encode_utf16().count(),
        digits.len(),
        suffix.encode_utf16().count(),
    );
    let shorten =
        |len: usize, extra: usize, min: usize| len.saturating_sub(extra).max(min).min(len);
    let over = |p: usize, r: usize, s: usize| (p + r + s).saturating_sub(255);
    p = shorten(p, over(p, r, s), 3);
    let extra = over(p, r, s);
    if extra > 0 {
        s = shorten(s, extra, if suffix.starts_with('.') { 4 } else { 0 });
        // The second pass intentionally uses the same excess as the first.
        s = shorten(s, extra, 3);
        let rest = over(p, r, s);
        if rest <= r.saturating_sub(5) {
            r = shorten(r, rest, 5);
        }
    }
    let units = base
        .encode_utf16()
        .take(p)
        .chain(digits.encode_utf16().take(r))
        .chain(suffix.encode_utf16().take(s));
    let name: String = char::decode_utf16(units)
        .map(|c| c.unwrap_or('?'))
        .collect();
    file_name(&name)
}

/// Create exclusively, retaining a relative directory when supplied.
pub fn create_temp_file(
    prefix: Option<&str>,
    suffix: Option<&str>,
    dir: Option<&Path>,
) -> crate::java::lang::throwable::JResult<std::path::PathBuf> {
    use crate::java::lang::throwable::JavaException;
    use std::{
        fs::{File, OpenOptions},
        io::Read,
    };
    let prefix = prefix.ok_or_else(|| {
        JavaException::new(
            "java.lang.NullPointerException",
            r#"Cannot invoke "String.length()" because "<parameter1>" is null"#,
        )
    })?;
    if prefix.encode_utf16().count() < 3 {
        return Err(JavaException::new(
            "java.lang.IllegalArgumentException",
            format!("Prefix string \"{prefix}\" too short: length must be at least 3"),
        ));
    }
    let suffix = suffix.unwrap_or(".tmp");
    let directory = dir.map_or_else(std::env::temp_dir, Path::to_owned);
    let exception = |e: io::Error| {
        let detail = e.to_string();
        let msg = detail.split(" (os error ").next().unwrap_or(&detail);
        JavaException::new("java.io.IOException", msg)
    };
    let mut random = File::open("/dev/urandom").map_err(exception)?;
    loop {
        let mut bytes = [0; 8];
        random.read_exact(&mut bytes).map_err(exception)?;
        let name = temporary_name(prefix, u64::from_ne_bytes(bytes), suffix);
        if name.contains(['/', '\0']) || directory.as_os_str().as_encoded_bytes().contains(&0) {
            return Err(JavaException::new(
                "java.io.IOException",
                format!("Unable to create temporary file, {name}"),
            ));
        }
        let path = directory.join(name);
        match OpenOptions::new().write(true).create_new(true).open(&path) {
            Ok(_) => return Ok(path),
            Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(exception(e)),
        }
    }
}

use std::{
    ffi::OsString,
    os::unix::ffi::{OsStrExt, OsStringExt},
    path::PathBuf,
};

/// UnixPath.toUri uses the original file name bytes, including ill-formed UTF-8.
/// A Path obtained from a URI can still contain a trailing decoded slash.
pub fn path_uri(path: &Path) -> io::Result<String> {
    let path = if path.is_absolute() {
        path.to_owned()
    } else {
        std::env::current_dir()?.join(path)
    };
    const HEX: &[u8] = b"0123456789ABCDEF";
    let mut uri = String::from("file://");
    for &b in path.as_os_str().as_bytes() {
        if b.is_ascii_alphanumeric() || b"-_.!~*'();/:@&=+$,".contains(&b) {
            uri.push(b as char);
        } else {
            uri.push('%');
            uri.push(HEX[(b >> 4) as usize] as char);
            uri.push(HEX[(b & 15) as usize] as char);
        }
    }
    if !uri.ends_with('/') && path.is_dir() {
        uri.push('/');
    }
    Ok(uri)
}

/// Resolve a normalized child path without removing interior dot segments.
pub fn unix_child(parent: &Path, name: &str) -> PathBuf {
    if name.starts_with('/') || parent.as_os_str().is_empty() {
        return PathBuf::from(name);
    }
    if name.is_empty() {
        return parent.to_owned();
    }
    let mut out = parent.as_os_str().to_owned();
    if out != "/" {
        out.push("/");
    }
    out.push(name);
    out.into()
}
fn last_component(path: &Path) -> Option<usize> {
    let bytes = path.as_os_str().as_bytes();
    if bytes == b"/" {
        return None;
    }
    let component = bytes.strip_suffix(b"/").unwrap_or(bytes);
    Some(
        component
            .iter()
            .rposition(|&b| b == b'/')
            .map_or(0, |i| i + 1),
    )
}
pub fn unix_file_name(path: &Path) -> Option<String> {
    last_component(path)
        .map(|i| String::from_utf8_lossy(&path.as_os_str().as_bytes()[i..]).into_owned())
}
pub fn unix_sibling(path: &Path, name: &str) -> PathBuf {
    match last_component(path) {
        None | Some(0) => PathBuf::from(name),
        Some(i) => {
            let bytes = path.as_os_str().as_bytes();
            let parent = OsString::from_vec(bytes[..(i - 1).max(1)].to_vec());
            unix_child(Path::new(&parent), name)
        }
    }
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

    #[test]
    fn unix_uri_retains_raw_bytes_and_dot_segments() {
        let file = Path::new(std::ffi::OsStr::from_bytes(b"/a/../\xff z"));
        assert_eq!(path_uri(file).unwrap(), "file:///a/../%FF%20z");
        assert_eq!(unix_file_name(file).unwrap(), "\u{fffd} z");
        assert_eq!(unix_sibling(file, "./b").as_os_str(), "/a/.././b");
        assert_eq!(unix_child(Path::new("/a/"), "b").as_os_str(), "/a//b");
    }
}
