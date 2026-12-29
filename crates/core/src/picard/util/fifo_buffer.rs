//! A two-thread FIFO for byte streams, with a separate optional reporting thread.
use super::circular_byte_buffer::CircularByteBuffer;
use crate::helpers::{exceptions, jvm_heap, lifecycle::log, uncaught::describe};
use crate::picard::cmdline::command_line_program::NativeResult;
use rupicard_jdk::java::lang::throwable::ThrowableRef;
use rupicard_jdk::java::text::decimal_format::{self, DecimalFormat, with_pattern};
use std::{
    io::{self, Read, Write},
    sync::mpsc,
    thread,
    time::Duration,
};

#[derive(Default)]
struct LoggingExceptionHandler {
    throwable: Option<ThrowableRef>,
}
#[allow(non_snake_case)]
impl LoggingExceptionHandler {
    fn uncaughtException(&mut self, name: &str, error: ThrowableRef) {
        log("FifoBuffer")
            .errorWithThrowable(&describe(&error), ["Exception caught on thread ", name]);
        self.throwable = Some(error);
    }
}
fn new_buffer(size: i32) -> Result<Vec<u8>, ThrowableRef> {
    Ok(vec![0; jvm_heap::array_length(size, 1)?])
}
struct InputWorker;
impl InputWorker {
    fn run(
        input: &mut impl Read,
        fifo: &CircularByteBuffer,
        size: i32,
    ) -> Result<(), ThrowableRef> {
        let mut buf = new_buffer(size)?;
        loop {
            let n = match input.read(&mut buf) {
                // InputStream.read(byte[0]) returns zero even at EOF.
                Ok(0) if buf.is_empty() => {
                    thread::yield_now();
                    continue;
                }
                Ok(0) => break,
                Ok(n) => n as i32,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => {
                    let class = "htsjdk.samtools.util.RuntimeIOException";
                    let message = format!("java.io.IOException: {e}");
                    return Err(exceptions::caused(exceptions::error(class, message), e));
                }
            };
            let mut pos = 0;
            while pos < n {
                pos += fifo.write(&buf, pos, n - pos)?;
            }
        }
        Ok(())
    }
}
struct OutputWorker;
impl OutputWorker {
    fn run(
        output: &mut impl Write,
        fifo: &CircularByteBuffer,
        size: i32,
        auto_flush: bool,
    ) -> Result<(), ThrowableRef> {
        let mut buf = new_buffer(size)?;
        loop {
            let n = fifo.read(&mut buf, 0, size)?;
            if n == 0 && fifo.isClosed() {
                break;
            }
            // Java PrintStream records I/O errors internally. Picard never checks its error flag.
            let _ = output.write_all(&buf[..n as usize]);
            if auto_flush {
                let _ = output.flush();
            }
        }
        Ok(())
    }
}
struct DebugWorker;
impl DebugWorker {
    fn run(fifo: &CircularByteBuffer, name: Option<&str>, seconds: i32, stop: mpsc::Receiver<()>) {
        let log = log("FifoBuffer");
        loop {
            let capacity = fifo.getCapacity();
            let used = fifo.getBytesAvailableToRead();
            log.infoLazy(|| {
                let prefix = name.map_or_else(String::new, |n| format!("{n} "));
                let pct = decimal_format::format(
                    &DecimalFormat::percent_instance(),
                    f64::from(used) / f64::from(capacity),
                );
                let grouped = |n: i32| decimal_format::format(&with_pattern("#,##0"), f64::from(n));
                let (used, capacity) = (grouped(used), grouped(capacity));
                format!("Fifo buffer {prefix}used {used} / {capacity} ({pct}).")
            });
            let ms = seconds.wrapping_mul(1000);
            if ms < 0
                || stop.recv_timeout(Duration::from_millis(ms as u64))
                    != Err(mpsc::RecvTimeoutError::Timeout)
            {
                break;
            }
        }
    }
}

pub struct FifoBuffer<R = io::Stdin, W = io::Stdout> {
    input: R,
    output: W,
    pub buffer_size: i32,
    pub io_size: i32,
    pub debug_frequency: i32,
    pub name: Option<String>,
    /// System.out flushes on byte-array writes. A plain PrintStream does not.
    pub auto_flush: bool,
}
impl Default for FifoBuffer {
    fn default() -> Self {
        Self::new()
    }
}
impl FifoBuffer {
    pub fn new() -> Self {
        Self {
            auto_flush: true,
            ..Self::withStreams(io::stdin(), io::stdout())
        }
    }
}
#[allow(non_snake_case)]
impl<R: Read + Send, W: Write + Send> FifoBuffer<R, W> {
    pub fn withStreams(input: R, output: W) -> Self {
        Self {
            input,
            output,
            buffer_size: 512 * 1024 * 1024,
            io_size: 64 * 1024,
            debug_frequency: 0,
            name: None,
            auto_flush: false,
        }
    }
    pub fn doWork(&mut self) -> NativeResult<i32> {
        let fifo = CircularByteBuffer::new(self.buffer_size)?;
        let size = self.io_size;
        let auto_flush = self.auto_flush;
        let (stop, rx) = mpsc::channel();
        let input = &mut self.input;
        let output = &mut self.output;
        let name = self.name.as_deref();
        let seconds = self.debug_frequency;
        let mut input_error = LoggingExceptionHandler::default();
        thread::scope(|scope| {
            let fifo = &fifo;
            if seconds > 0 {
                scope.spawn(move || DebugWorker::run(fifo, name, seconds, rx));
            }
            scope.spawn(|| {
                struct Close<'a>(&'a CircularByteBuffer);
                impl Drop for Close<'_> {
                    fn drop(&mut self) {
                        self.0.close();
                    }
                }
                let _close = Close(fifo);
                if let Err(e) = InputWorker::run(input, fifo, size) {
                    input_error.uncaughtException("Fifo Input Thread", e);
                }
            });
            scope.spawn(move || {
                // The Java output worker gets a separate handler. Its exceptions are logged only.
                if let Err(e) = OutputWorker::run(output, fifo, size, auto_flush) {
                    LoggingExceptionHandler::default().uncaughtException("Fifo Output Thread", e);
                }
                drop(stop);
            });
        });
        if let Some(cause) = input_error.throwable {
            let error = exceptions::picard_error("Exception on input thread.");
            return Err(exceptions::caused(error, cause).into());
        }
        Ok(0)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn preserves_binary_data_across_small_writes() {
        let bytes = (0..=255).cycle().take(4353).collect::<Vec<u8>>();
        let mut out = Vec::new();
        let mut f = FifoBuffer::withStreams(&bytes[..], &mut out);
        f.buffer_size = 17;
        f.io_size = 256;
        assert_eq!(f.doWork().unwrap(), 0);
        assert_eq!(bytes, out);
    }
    #[test]
    fn supplied_stream_keeps_its_flush_policy() {
        #[derive(Default)]
        struct Sink {
            flushed: usize,
            written: usize,
        }
        impl Write for Sink {
            fn write(&mut self, b: &[u8]) -> io::Result<usize> {
                self.written += b.len();
                Ok(b.len())
            }
            fn flush(&mut self) -> io::Result<()> {
                self.flushed += 1;
                Ok(())
            }
        }
        for flush in [false, true] {
            let mut sink = Sink::default();
            let mut fifo = FifoBuffer::withStreams(&b"x"[..], &mut sink);
            fifo.buffer_size = 2;
            fifo.auto_flush = flush;
            fifo.doWork().unwrap();
            assert_eq!(sink.written, 1);
            assert_eq!(sink.flushed, usize::from(flush));
        }
    }
    #[test]
    fn input_failure_closes_and_reports() {
        struct Broken;
        impl Read for Broken {
            fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
                Err(io::Error::other("read failed"))
            }
        }
        let mut f = FifoBuffer::withStreams(Broken, io::sink());
        f.buffer_size = 16;
        assert!(
            f.doWork()
                .unwrap_err()
                .to_string()
                .contains("Exception on input thread.")
        );
    }
}
