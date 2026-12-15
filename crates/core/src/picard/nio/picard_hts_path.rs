//! Port of `picard/nio/PicardHtsPath.java` (owner: S0C).
//!
//! The path semantics (URI parsing, escaping, the file system lookup) are
//! HTSJDK's and stay in Java; Picard's own part is which call is made and how
//! an IOException is wrapped. `isOther`, `fromPath`, `resolve` and
//! `replaceExtension` need `java.nio.file.Path` operations that no family
//! offers yet (status/S0C.md lists them with their callers).

use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime;

use crate::picard::picard_exception::throwable;

/// The class.
pub const CLASS: &str = "picard.nio.PicardHtsPath";

const RUNTIME_IO_EXCEPTION: &str = "htsjdk.samtools.util.RuntimeIOException";

/// A path specifier: the raw input string it was made from.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PicardHtsPath {
    raw: JavaString,
}

impl PicardHtsPath {
    /// `new PicardHtsPath(rawInputString)` of a string that Java has already
    /// accepted (Barclay constructed the object it comes from).
    pub fn new(raw: JavaString) -> PicardHtsPath {
        PicardHtsPath { raw }
    }

    /// `new PicardHtsPath(file)`: the raw string is the file's URI.
    pub fn from_file<T: Transport>(
        ch: &mut Channel<T>,
        file: &JavaString,
    ) -> Result<PicardHtsPath, Fault> {
        Ok(PicardHtsPath::new(runtime::file_to_uri(ch, file)?))
    }

    /// `getRawInputString()`.
    pub fn raw_input_string(&self) -> &JavaString {
        &self.raw
    }

    /// `getScheme()`.
    pub fn scheme<T: Transport>(&self, ch: &mut Channel<T>) -> Result<Option<JavaString>, Fault> {
        runtime::hts_path_scheme(ch, &self.raw)
    }

    /// `getURIString()`.
    pub fn uri_string<T: Transport>(&self, ch: &mut Channel<T>) -> Result<JavaString, Fault> {
        runtime::hts_path_uri_string(ch, &self.raw)?
            .ok_or_else(|| Fault::Internal("HtsPath.getURIString() is null".to_string()))
    }

    /// `toPath().toFile()`, as `File.getPath()`. `toPath` wraps an
    /// IOException in a RuntimeIOException.
    pub fn to_file<T: Transport>(&self, ch: &mut Channel<T>) -> Result<JavaString, Fault> {
        let uri = self.uri_string(ch)?;
        match runtime::io_util_path_file(ch, &uri) {
            Err(Fault::Thrown(t))
                if runtime::token_instanceof(ch, t.id, "java.io.IOException")? =>
            {
                // new RuntimeIOException(e): its message is e.toString()
                let message = t.chain[0].to_string.clone();
                Err(throwable(
                    ch,
                    RUNTIME_IO_EXCEPTION,
                    Some(&message),
                    Some(&t),
                ))
            }
            r => r,
        }
    }
}
