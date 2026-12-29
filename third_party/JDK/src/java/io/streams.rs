//! Streams of `java.io` and `java.util.zip`. The model of their buffers is `java_behavior::stream_buffering`.
use crate::java::lang::throwable::JavaException;
pub use java_behavior::stream_buffering::{
    Available, BufferedInput, GZIP_HEADER, GzipInput, INFLATER_BUFFER_SIZE, JavaError,
    NoneAvailable, TextOutput,
};
use std::{
    fs::File,
    io::{self, Read, Seek, SeekFrom},
};

/// The exception that one of these classes raised itself.
pub fn thrown(error: &io::Error) -> Option<JavaException> {
    let error = error.get_ref()?.downcast_ref::<JavaError>()?;
    Some(JavaException {
        class: error.class,
        message: error.message.as_deref().map(Into::into),
    })
}

/// `java.io.FileInputStream`, whose documentation has the rules for `available` and `skip`.
pub struct FileInputStream(pub File);

impl Read for FileInputStream {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        self.0.read(out)
    }
}

impl Available for FileInputStream {
    /// What remains of the file, and 0 behind its end.
    fn available(&mut self) -> io::Result<usize> {
        let left = self
            .0
            .metadata()?
            .len()
            .saturating_sub(self.0.stream_position()?);
        Ok(left.min(i32::MAX as u64) as usize)
    }
    /// Also goes behind the end of the file.
    fn skip(&mut self, n: u64) -> io::Result<u64> {
        self.0.seek(SeekFrom::Current(n as i64))?;
        Ok(n)
    }
}
