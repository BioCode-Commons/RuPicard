//! Local path rules shared by fingerprint commands.
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use rupicard_jdk::java::io::file;
use std::{io, os::unix::ffi::OsStrExt, path::Path};

/// `path.toUri().toString()`. A Path has no repeated separators. The hash of this
/// text decides the order of the read groups in the output.
pub(crate) fn path_uri(path: &Path) -> io::Result<String> {
    file::path_uri(&IOUtil::filePath(path))
}

/// Path.of strips trailing separators. Path.toUri adds one to a directory.
/// SamReader.Type returns extensions without the leading period.
pub(crate) fn has_read_suffix(p: &Path) -> bool {
    let mut bytes = p.as_os_str().as_bytes();
    while let Some(path) = bytes.strip_suffix(b"/") {
        bytes = path;
    }
    [b"bam".as_slice(), b"sam", b"cram"]
        .iter()
        .any(|suffix| bytes.ends_with(suffix))
        && !Path::new(std::ffi::OsStr::from_bytes(bytes)).is_dir()
}
