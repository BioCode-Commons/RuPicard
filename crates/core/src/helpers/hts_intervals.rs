//! Adapters for the interval and reference commands. Keep the Java effects
//! in call order, including a close exception suppressed on a failed write.
use super::hts_records::exception;
use crate::picard::picard_exception::{picard_exception_from, throwable};
use ruhtsjdk::htsjdk::samtools::SAMException;
use ruhtsjdk::htsjdk::samtools::util::{IntervalList, IntervalListWriter};
use ruhtsjdk::htsjdk::tribble::TribbleException;
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{bytes, runtime};
use std::io;

pub(crate) fn unmapped(e: impl std::fmt::Display) -> Fault {
    Fault::Internal(format!("unmapped interval/reference error: {e}"))
}

/// An interval list or a dictionary that cannot be read: the typed
/// exceptions of the library, without a cause.
pub(crate) fn input_error<T: Transport>(ch: &mut Channel<T>, e: io::Error) -> Fault {
    let mut cause: Option<&(dyn std::error::Error + 'static)> = Some(&e);
    while let Some(inner) = cause {
        if let Some(t) = inner.downcast_ref::<TribbleException>()
            && t.getCause().is_none()
        {
            return exception(ch, t.getClassName(), Some(t.getMessage().to_string()));
        }
        if let Some(t) = inner.downcast_ref::<SAMException>()
            && t.getCause().is_none()
        {
            return exception(ch, t.getClassName(), t.getMessage().map(str::to_owned));
        }
        cause = match inner
            .downcast_ref::<io::Error>()
            .and_then(io::Error::get_ref)
        {
            Some(wrapped) => Some(wrapped),
            None => inner.source(),
        };
    }
    unmapped(e)
}

/// `sequenceDictionary.method(..)` on the null dictionary of a reference.
pub(crate) fn no_dictionary<T: Transport>(ch: &mut Channel<T>, call: &str, name: &str) -> Fault {
    exception(
        ch,
        "java.lang.NullPointerException",
        Some(format!(
            "Cannot invoke \"htsjdk.samtools.SAMSequenceDictionary.{call}\" because \"{name}\" is null"
        )),
    )
}

pub(crate) fn log<T: Transport>(
    ch: &mut Channel<T>,
    class: &str,
    level: runtime::Level,
    message: &str,
) -> Result<(), Fault> {
    runtime::log(
        ch,
        class,
        level,
        None,
        &[Value::Str(JavaString::of(message))],
    )?;
    ch.flush()
}

pub(crate) fn io_exception<T: Transport>(ch: &mut Channel<T>, e: io::Error) -> Fault {
    match e.kind() {
        io::ErrorKind::FileTooLarge => {
            exception(ch, "java.io.IOException", Some("File too large".into()))
        }
        _ => unmapped(e),
    }
}

// IntervalListWriter opens first and then encodes the SAM header. Retry
// only an actual failed open, never a failure in header serialization.
pub(crate) fn interval_open_error<T: Transport>(
    ch: &mut Channel<T>,
    output: &str,
    e: io::Error,
) -> Fault {
    if e.raw_os_error().is_none()
        || !matches!(
            e.kind(),
            io::ErrorKind::PermissionDenied
                | io::ErrorKind::ExecutableFileBusy
                | io::ErrorKind::NotFound
                | io::ErrorKind::IsADirectory
        )
    {
        return unmapped(e);
    }
    let path = JavaString::of(output);
    match bytes::write_text(ch, bytes::Write::BufferedWriter, &path, &[]) {
        Err(Fault::Thrown(cause)) => {
            let uri = match runtime::hts_path_uri_string(ch, &path) {
                Ok(Some(s)) => s,
                Ok(None) => return unmapped(e),
                Err(f) => return f,
            };
            let message = JavaString::of(&format!("Error opening file for writing: {uri}"));
            throwable(
                ch,
                "htsjdk.samtools.SAMException",
                Some(&message),
                Some(&cause),
            )
        }
        Err(f) => f,
        Ok(()) => unmapped(e),
    }
}

pub(crate) fn write_intervals<T: Transport>(
    ch: &mut Channel<T>,
    list: &IntervalList,
    output: &str,
) -> Result<(), Fault> {
    let mut out = IntervalListWriter::withHeader(output, list.getHeader())
        .map_err(|e| interval_open_error(ch, output, e))?;
    let body = list
        .iterator()
        .try_for_each(|i| out.write(i))
        .map_err(|e| io_exception(ch, e));
    let close = out.close().map_err(|e| io_exception(ch, e));
    let cause = match (body, close) {
        (Ok(()), Ok(())) => return Ok(()),
        (Err(Fault::Thrown(first)), Err(Fault::Thrown(second))) => {
            runtime::token_suppress(ch, first.id, second.id)?;
            first
        }
        (Err(Fault::Thrown(t)), Ok(())) | (Ok(()), Err(Fault::Thrown(t))) => t,
        (Err(e), _) | (_, Err(e)) => return Err(e),
    };
    let path = runtime::file_absolute_path(ch, &JavaString::of(output))?;
    let message = JavaString::of(&format!("Error writing out interval list to file: {path}"));
    Err(throwable(
        ch,
        "htsjdk.samtools.SAMException",
        Some(&message),
        Some(&cause),
    ))
}

// Both FASTA commands attach the absolute output path to body failures.
pub(crate) fn fasta_write_error<T: Transport>(
    ch: &mut Channel<T>,
    path: &str,
    e: io::Error,
) -> Fault {
    let cause = match io_exception(ch, e) {
        Fault::Thrown(t) => t,
        f => return f,
    };
    let path = match runtime::file_absolute_path(ch, &JavaString::of(path)) {
        Ok(p) => p,
        Err(f) => return f,
    };
    picard_exception_from(
        ch,
        &JavaString::of(&format!("Error writing to file {path}")),
        &cause,
    )
}

// ProgressLogger.record(String, int) has no read name.
pub(crate) struct Progress {
    class: &'static str,
    frequency: i64,
    verb: &'static str,
    noun: &'static str,
    started: i64,
    last: Option<i64>,
    pub(crate) count: i64,
}
impl Progress {
    pub(crate) fn new<T: Transport>(
        ch: &mut Channel<T>,
        class: &'static str,
        frequency: i64,
        verb: &'static str,
        noun: &'static str,
    ) -> Result<Self, Fault> {
        Ok(Self {
            class,
            frequency,
            verb,
            noun,
            started: runtime::now(ch)?.0,
            last: None,
            count: 0,
        })
    }
    pub(crate) fn elapsed<T: Transport>(&self, ch: &mut Channel<T>) -> Result<i64, Fault> {
        Ok(runtime::now(ch)?.0.wrapping_sub(self.started) / 1000)
    }
    pub(crate) fn record<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        chr: &str,
        pos: i32,
    ) -> Result<(), Fault> {
        if self.last.is_none() {
            self.last = Some(runtime::now(ch)?.0);
        }
        self.count = self.count.wrapping_add(1);
        if self.count % self.frequency == 0 {
            let now = runtime::now(ch)?.0;
            let seconds = now.wrapping_sub(self.started) / 1000;
            let period = now.wrapping_sub(self.last.replace(now).unwrap_or(now)) / 1000;
            let text = runtime::format(
                ch,
                "%s %,13d %s.  Elapsed time: %02d:%02d:%02ds.  Time for last %,d: %,4ds.  Last read position: %s:%,d",
                &[
                    Value::Str(JavaString::of(self.verb)),
                    Value::Long(self.count),
                    Value::Str(JavaString::of(self.noun)),
                    Value::Long(seconds / 3600),
                    Value::Long(seconds / 60 % 60),
                    Value::Long(seconds % 60),
                    Value::Long(self.frequency),
                    Value::Long(period),
                    Value::Str(JavaString::of(chr)),
                    Value::Int(pos),
                ],
            )?;
            log(
                ch,
                self.class,
                runtime::Level::Info,
                &text.to_string_lossy(),
            )?;
        }
        Ok(())
    }
}
