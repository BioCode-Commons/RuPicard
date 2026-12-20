//! Shared carrier access and the single, uncompressed HTSJDK FASTQ sink.
use std::fs::File;
use std::io::BufWriter;

use ruhtsjdk::htsjdk::samtools::SAMRecordError;
use ruhtsjdk::htsjdk::samtools::fastq::{BasicFastqWriter, FastqRecord};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};

use super::hts_records as hts;
use crate::picard::cmdline::command_line_program::Clp;
use crate::picard::picard_exception::throwable;

pub(crate) fn flag<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
    key: &str,
) -> Result<bool, Fault> {
    match hts::field(clp, class, key)? {
        Value::Bool(v) => Ok(v),
        _ => Err(Fault::Internal(format!("invalid flag {key}"))),
    }
}

pub(crate) fn number<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
    key: &str,
) -> Result<Option<i32>, Fault> {
    match hts::field(clp, class, key)? {
        Value::Null => Ok(None),
        Value::Int(v) => Ok(Some(v)),
        _ => Err(Fault::Internal(format!("invalid integer {key}"))),
    }
}

pub(crate) fn text<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
    key: &str,
) -> Result<Option<String>, Fault> {
    match hts::field(clp, class, key)? {
        Value::Null => Ok(None),
        Value::Str(v) => v
            .to_string_exact()
            .map(Some)
            .ok_or_else(|| Fault::Internal(format!("invalid UTF-16 {key}"))),
        _ => Err(Fault::Internal(format!("invalid string {key}"))),
    }
}

pub(crate) fn record_error<T: Transport>(ch: &mut Channel<T>, e: SAMRecordError) -> Fault {
    hts::exception(ch, e.className(), e.getMessageOrNull().map(str::to_owned))
}

pub(crate) struct Writer {
    path: JavaString,
    inner: BasicFastqWriter<BufWriter<File>>,
    failed: bool,
}

impl Writer {
    pub(crate) fn open<T: Transport>(
        ch: &mut Channel<T>,
        output: &str,
        md5: bool,
    ) -> Result<Self, Fault> {
        let path = JavaString::of(output);
        bytes::assert_file_is_writable(ch, &path)?;
        let inner = match BasicFastqWriter::createWithMd5(output, md5) {
            Ok(w) => w,
            Err(_) => {
                // IOUtil.openFileForWriting wraps Files.newOutputStream in SAMException.
                // As in hts_records, request the JVM cause only after a failed create.
                match bytes::write_text(ch, bytes::Write::BufferedWriter, &path, &[]) {
                    Err(Fault::Thrown(cause)) => {
                        let uri = runtime::hts_path_uri_string(ch, &path)?
                            .ok_or_else(|| Fault::Internal("missing output URI".into()))?;
                        let msg = JavaString::of(&format!("Error opening file for writing: {uri}"));
                        let fault =
                            throwable(ch, "htsjdk.samtools.SAMException", Some(&msg), Some(&cause));
                        runtime::token_release(ch, cause.id)?;
                        return Err(fault);
                    }
                    Err(e) => return Err(e),
                    Ok(()) => {
                        return Err(Fault::Internal(
                            "failed FASTQ create succeeded on retry".into(),
                        ));
                    }
                }
            }
        };
        Ok(Self {
            path,
            inner,
            failed: false,
        })
    }

    // BasicFastqWriter checks its PrintStream at close, after the whole read loop.
    pub(crate) fn write(&mut self, rec: &FastqRecord) {
        self.failed |= self.inner.write(rec).is_err();
    }

    pub(crate) fn close<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<(), Fault> {
        if self.failed || self.inner.close().is_err() {
            let path = runtime::file_absolute_path(ch, &self.path)?;
            return Err(hts::exception(
                ch,
                "htsjdk.samtools.SAMException",
                Some(format!("Error in writing fastq file {path}")),
            ));
        }
        Ok(())
    }
}
