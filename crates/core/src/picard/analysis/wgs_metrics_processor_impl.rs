//! ProgressLogger for the WGS processor. Reference N positions do not
//! count towards either STOP_AFTER or the ten-million-locus boundary.

use super::collect_wgs_metrics::CLASS;
use ruhtsjdk::htsjdk::samtools::util::LocusInfo;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_spi::runtime::{self, Level};

pub(super) struct Progress {
    start: i64,
    last: Option<i64>,
    count: i64,
}
impl Progress {
    pub fn new<T: Transport>(ch: &mut Channel<T>) -> Result<Self, Fault> {
        Ok(Self {
            start: runtime::now(ch)?.0,
            last: None,
            count: 0,
        })
    }
    pub fn record<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        info: &LocusInfo,
        stop: i64,
    ) -> Result<bool, Fault> {
        if self.last.is_none() {
            self.last = Some(runtime::now(ch)?.0);
        }
        self.count += 1;
        if self.count % 10_000_000 == 0 {
            let now = runtime::now(ch)?.0;
            let period = (now - self.last.replace(now).unwrap_or(now)) / 1000;
            let s = (now - self.start) / 1000;
            let msg = runtime::format(
                ch,
                "Processed %,13d loci.  Elapsed time: %02d:%02d:%02ds.  Time for last 10,000,000: %,4ds.  Last read position: %s:%,d",
                &[
                    Value::Long(self.count),
                    Value::Long(s / 3600),
                    Value::Long(s / 60 % 60),
                    Value::Long(s % 60),
                    Value::Long(period),
                    Value::str(info.getSequenceName().unwrap_or("null")),
                    Value::Int(info.getPosition()),
                ],
            )?;
            runtime::log(ch, CLASS, Level::Info, None, &[Value::Str(msg)])?;
            ch.flush()?;
        }
        Ok(stop > 0 && self.count >= stop)
    }
}

// The iterator itself can warn on construction and at its first capped
// position. Keep the message and let HTSJDK in the JVM timestamp and filter it.
use ruhtsjdk::htsjdk::samtools::util::{Log, LogStream};
use std::{
    io::{self, Write},
    sync::mpsc,
};

struct Warnings(mpsc::Sender<Vec<u8>>);
impl Write for Warnings {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.0
            .send(bytes.to_vec())
            .map_err(|_| io::ErrorKind::BrokenPipe)?;
        Ok(bytes.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

pub(super) struct LocusLog {
    old: LogStream,
    queue: mpsc::Receiver<Vec<u8>>,
}
impl LocusLog {
    pub fn new() -> Self {
        let old = Log::getGlobalPrintStream();
        let (sender, queue) = mpsc::channel();
        Log::setGlobalPrintStream(LogStream::new(Warnings(sender)));
        Self { old, queue }
    }
    pub fn replay<T: Transport>(&self, ch: &mut Channel<T>) -> Result<(), Fault> {
        for bytes in self.queue.try_iter() {
            let line = String::from_utf8_lossy(&bytes);
            let mut fields = line.trim_end_matches('\n').splitn(4, '\t');
            if let (Some("WARNING"), Some(_), Some("AbstractLocusIterator"), Some(msg)) =
                (fields.next(), fields.next(), fields.next(), fields.next())
            {
                runtime::log(
                    ch,
                    "htsjdk.samtools.util.AbstractLocusIterator",
                    Level::Warning,
                    None,
                    &[Value::str(msg)],
                )?;
            } else {
                return Err(Fault::Internal(format!("unexpected locus log: {line}")));
            }
        }
        Ok(())
    }
}
impl Drop for LocusLog {
    fn drop(&mut self) {
        Log::setGlobalPrintStream(self.old.clone());
    }
}
