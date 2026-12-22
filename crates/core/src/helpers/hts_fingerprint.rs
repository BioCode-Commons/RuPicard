//! RuHTSJDK locus log forwarding for the pending fingerprint reader.
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_spi::runtime::{self, Level};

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

pub(crate) struct LocusLog {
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
