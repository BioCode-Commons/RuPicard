//! Service family 5, Reference and bytes (PLAN-v1 3.4; docs/BOUNDARY.md).
//! Until B5 takes it over it holds S0B's three operations. Java side:
//! `org.rupicard.boot.svc.Family5`. A path is the `getPath()` of stock's File.

use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::wire::{JavaString, Reader};

/// The family number.
pub const SERVICE: u8 = 5;

/// A file check of HTSJDK's `IOUtil`.
pub const OP_CHECK: u8 = 0;
/// A path operation of `java.io.File`.
pub const OP_PATH: u8 = 1;
/// A few texts written to a file.
pub const OP_WRITE_TEXT: u8 = 2;
/// Obtain an unchecked exception from the JVM's strict UTF-8 decoder.
const OP_UTF8_LINES_ERROR: u8 = 3;

/// Send at most four bytes starting at the first failed UTF-8 sequence.
/// The JVM supplies both the diagnostic and the live cause.
pub fn utf8_lines_error<T: Transport>(ch: &mut Channel<T>, bad: &[u8]) -> Fault {
    ch.req().bytes(&bad[..bad.len().min(4)]);
    match ch.call_ok(SERVICE, OP_UTF8_LINES_ERROR, 0) {
        Err(e) => e,
        Ok(_) => Fault::Internal("JVM accepted malformed UTF-8".into()),
    }
}

const CHECK_WRITABLE: u8 = 0;
const PATH_NAME: u8 = 0;
const PATH_PARENT: u8 = 1;
const PATH_CHILD: u8 = 2;

/// CHECK: `IOUtil.assertFileIsWritable(new File(path))`.
pub fn assert_file_is_writable<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
) -> Result<(), Fault> {
    ch.req().u8(CHECK_WRITABLE).java(path)?;
    Ok(ch.call_ok(SERVICE, OP_CHECK, 0)?.end()?)
}

fn string(mut r: Reader<'_>) -> Result<JavaString, Fault> {
    let s = r.java()?;
    r.end()?;
    Ok(s)
}

/// PATH: `new File(path).getName()`.
pub fn file_name<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
) -> Result<JavaString, Fault> {
    ch.req().u8(PATH_NAME).java(path)?;
    string(ch.call_ok(SERVICE, OP_PATH, 0)?)
}

/// PATH: `new File(path).getParentFile()`.
pub fn file_parent<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
) -> Result<Option<JavaString>, Fault> {
    ch.req().u8(PATH_PARENT).java(path)?;
    let mut r = ch.call_ok(SERVICE, OP_PATH, 0)?;
    let s = r.java_opt()?;
    r.end()?;
    Ok(s)
}

/// PATH: `new File(parent, child)`, where the parent is a File or null.
pub fn file_child<T: Transport>(
    ch: &mut Channel<T>,
    parent: Option<&JavaString>,
    child: &JavaString,
) -> Result<JavaString, Fault> {
    ch.req().u8(PATH_CHILD).java_opt(parent)?.java(child)?;
    string(ch.call_ok(SERVICE, OP_PATH, 0)?)
}

/// How stock writes a few texts to a file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Write {
    /// `new FileWriter(file)`, `write(text)` for each, `close()`. A character
    /// that the charset lacks is replaced. After a failed write stock does not
    /// close, so what the writer still holds is never written.
    FileWriter = 0,
    /// `Files.newBufferedWriter(path)` in a try-with-resources, `write(text)`
    /// for each. Strict UTF-8.
    BufferedWriter = 1,
    /// `Files.write(path, texts)`: each text is a line without its end. Strict
    /// UTF-8.
    Lines = 2,
}

/// WRITE_TEXT: the texts, written to `path` as `how` says. What any step throws
/// comes back as it is.
pub fn write_text<T: Transport>(
    ch: &mut Channel<T>,
    how: Write,
    path: &JavaString,
    texts: &[&JavaString],
) -> Result<(), Fault> {
    let w = ch.req();
    w.u8(how as u8).java(path)?.count(texts.len())?;
    for t in texts {
        w.java(t)?;
    }
    Ok(ch.call_ok(SERVICE, OP_WRITE_TEXT, 0)?.end()?)
}

/// CHECK: HTSJDK's regular input-file check.
pub fn assert_file_is_readable<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
) -> Result<(), Fault> {
    ch.req().u8(1).java(path)?;
    Ok(ch.call_ok(SERVICE, OP_CHECK, 0)?.end()?)
}

/// Replay IOUtil's open only when Rust failed to open this path.
pub fn failed_io_util_open<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
    writing: bool,
) -> Fault {
    let mut probe = || -> Result<(), Fault> {
        ch.req().u8(if writing { 3 } else { 2 }).java(path)?;
        Ok(ch.call_ok(SERVICE, OP_CHECK, 0)?.end()?)
    };
    match probe() {
        Err(f) => f,
        Ok(()) => Fault::Internal("IOUtil open succeeded after failed native open".into()),
    }
}

/// Ask for the actual FileInputStream or FileOutputStream exception only
/// when opening that path in Rust has failed.
pub fn stream_open_error<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
    output: bool,
) -> Fault {
    open_error(ch, path, if output { 5 } else { 4 })
}

/// CHECK: `IOUtil.assertDirectoryIsWritable(new File(path))`.
pub fn assert_directory_is_writable<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
) -> Result<(), Fault> {
    ch.req().u8(28).java(path)?;
    Ok(ch.call_ok(SERVICE, OP_CHECK, 0)?.end()?)
}

/// CHECK: `IOUtil.assertDirectoryIsReadable(new File(path))`.
pub fn assert_directory_is_readable<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
) -> Result<(), Fault> {
    ch.req().u8(29).java(path)?;
    Ok(ch.call_ok(SERVICE, OP_CHECK, 0)?.end()?)
}

/// Files.newOutputStream exception after a failed native create.
pub fn nio_output_open_error<T: Transport>(ch: &mut Channel<T>, path: &JavaString) -> Fault {
    open_error(ch, path, 6)
}

fn open_error<T: Transport>(ch: &mut Channel<T>, path: &JavaString, kind: u8) -> Fault {
    if let Err(e) = ch.req().u8(kind).java(path) {
        return e.into();
    }
    match ch.call_ok(SERVICE, OP_CHECK, 0) {
        Err(e) => e,
        Ok(_) => Fault::Internal("stream opened after native open failed".into()),
    }
}
