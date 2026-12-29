//! The lines that `CommandLineProgram.instanceMain` prints around a command, and the loggers.
//!
//! Three values describe the JVM in Picard. RuPicard has none, so it names itself in the place of
//! the virtual machine, says which DEFLATE library it uses, and prints the heap that a JVM started
//! here would be allowed to use ([`jvm_heap`]) as the memory.

use crate::{helpers::jvm_heap, picard::nio::path_provider};
use ruhtsjdk::htsjdk::samtools::util::Log;
use rupicard_jdk::java::text::decimal_format::{self, with_pattern};
use rupicard_jdk::java::util::date;
use std::{
    fs::{self, File},
    io::{self, LineWriter, StdoutLock, Write},
    os::fd::AsFd,
    time::{SystemTime, UNIX_EPOCH},
};

/// A Java `PrintStream`: a failed write raises no error, but the stream remembers it.
pub struct PrintStream<W> {
    output: W,
    trouble: bool,
}
impl<W: Write> PrintStream<W> {
    pub fn new(output: W) -> Self {
        Self {
            output,
            trouble: false,
        }
    }
    /// Flushes the stream and tells whether a write has ever failed.
    pub fn check_error(&mut self) -> bool {
        let _ = self.flush();
        self.trouble
    }
}
impl<W: Write> Write for PrintStream<W> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.trouble |= self.output.write_all(bytes).is_err();
        Ok(bytes.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        self.trouble |= self.output.flush().is_err();
        Ok(())
    }
}

/// `System.out`. Of Picard's commands only ViewSam asks for the error. The others go on and
/// succeed, for example if the reader of a pipe has gone.
///
/// It writes to a copy of the descriptor, because Rust's own stream takes a descriptor that
/// refuses every write (EBADF) for one that has taken it. If the caller has closed the standard
/// output, there is no error all the same: Rust has opened `/dev/null` in its place before `main`.
pub fn system_out() -> PrintStream<SystemOut> {
    let output = io::stdout();
    PrintStream::new(match output.as_fd().try_clone_to_owned() {
        Ok(copy) => SystemOut::Copy(LineWriter::new(File::from(copy))),
        Err(_) => SystemOut::Own(output.lock()),
    })
}

/// Where [`system_out`] writes. ViewSam asks it for every record, so there is no `dyn` here.
pub enum SystemOut {
    Copy(LineWriter<File>),
    /// Rust's own stream, if the descriptor cannot be copied.
    Own(StdoutLock<'static>),
}
impl Write for SystemOut {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        match self {
            Self::Copy(output) => output.write(bytes),
            Self::Own(output) => output.write(bytes),
        }
    }
    fn write_all(&mut self, bytes: &[u8]) -> io::Result<()> {
        match self {
            Self::Copy(output) => output.write_all(bytes),
            Self::Own(output) => output.write_all(bytes),
        }
    }
    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Copy(output) => output.flush(),
            Self::Own(output) => output.flush(),
        }
    }
}

/// `System.err`, which is as quiet about failed writes. Everything that a command prints there goes
/// through this or through [`log`]. `eprintln!` would end the command instead.
pub use ruhtsjdk::{err_print, err_println, system_err::SystemErr};

/// A logger in Picard's format, with local time: level, time stamp, simple class name, message.
/// `VERBOSITY` sets the level for all loggers of the process.
pub fn log(class: &str) -> Log {
    Log::getInstance(class)
}

/// A warning of Barclay, which logs through log4j: time of day, level, class, message.
pub fn log4j_warning(logger: &'static str, message: &str) {
    let time = SystemTime::now().duration_since(UNIX_EPOCH);
    let millis = time.map_or(0, |time| time.as_millis() as i64);
    let day = (millis + i64::from(date::offset_seconds(millis)) * 1000).rem_euclid(86_400_000);
    let (hour, minute) = (day / 3_600_000, day / 60_000 % 60);
    let (second, milli) = (day / 1000 % 60, day % 1000);
    err_println!("{hour:02}:{minute:02}:{second:02}.{milli:03} WARN  {logger} - {message}");
}

/// `[date] command line`.
pub fn command_line(line: &str) -> String {
    format!("[{}] {line}", date::now_string())
}

/// The line about user, host and software. Picard leaves it out if the host name has no address.
/// RuPicard does not ask: a slow name server would hold up every command.
pub fn executing_as(version: &str) -> Option<String> {
    let host = kernel("hostname")?;
    let arch = match std::env::consts::ARCH {
        "x86_64" => "amd64",
        arch => arch,
    };
    Some(format!(
        "[{}] Executing as {}@{host} on {} {} {arch}; RuPicard {}; Deflater: libdeflate; Inflater: libdeflate; {} Picard version: {version}",
        date::now_string(),
        user_name(),
        kernel("ostype")?,
        kernel("osrelease")?,
        env!("CARGO_PKG_VERSION"),
        path_provider::banner(&path_provider::values()),
    ))
}

/// The lines at the end of a command, also after an exception.
pub fn done(class: &str, started: SystemTime) -> String {
    let millis = started.elapsed().map_or(0, |time| time.as_millis());
    format!(
        "[{}] {class} done. Elapsed time: {} minutes.\nRuntime.totalMemory()={}",
        date::now_string(),
        elapsed_minutes(millis),
        jvm_heap::max_memory()
    )
}

fn elapsed_minutes(millis: u128) -> String {
    decimal_format::format(&with_pattern("#,##0.00"), millis as f64 / 60_000.0)
}

fn kernel(name: &str) -> Option<String> {
    let text = fs::read_to_string(format!("/proc/sys/kernel/{name}")).ok()?;
    Some(text.trim_end().to_owned())
}

/// The system property `user.name`: the account of the user id, else the environment's answer.
fn user_name() -> String {
    let account = || {
        let status = fs::read_to_string("/proc/self/status").ok()?;
        let ids = status.lines().find_map(|line| line.strip_prefix("Uid:"))?;
        let id = ids.split_whitespace().next()?;
        let accounts = fs::read_to_string("/etc/passwd").ok()?;
        accounts.lines().find_map(|line| {
            let mut cells = line.split(':');
            let name = cells.next()?;
            (cells.nth(1)? == id).then(|| name.to_owned())
        })
    };
    account()
        .or_else(|| std::env::var("USER").ok())
        .unwrap_or_else(|| "?".into())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::{
        env,
        process::{self, Command, Stdio},
    };

    /// Observed: `new DecimalFormat("#,##0.00").format(ms / (1000d * 60d))` on Temurin 17.
    #[test]
    fn elapsed_time_is_formatted_as_in_java() {
        for (millis, expected) in [
            (0, "0.00"),
            (299, "0.00"),
            (300, "0.01"),
            (7500, "0.12"),
            (22500, "0.38"),
            (37500, "0.62"),
            (60000, "1.00"),
            (3600000, "60.00"),
            (59999700, "1,000.00"),
            (600000000, "10,000.00"),
        ] {
            assert_eq!(elapsed_minutes(millis), expected, "{millis} ms");
        }
    }
    #[test]
    fn a_standard_output_that_refuses_every_write_is_an_error() {
        const CHILD: &str = "RUPICARD_TEST_STANDARD_OUTPUT";
        if env::var_os(CHILD).is_some() {
            let mut output = system_out();
            let _ = output.write_all(b"text\n");
            process::exit(if output.check_error() { 3 } else { 4 });
        }
        let program = env::current_exe().unwrap();
        let run = |output: Stdio| {
            let mut child = Command::new(&program);
            child.arg("a_standard_output_that_refuses").env(CHILD, "1");
            child.stdout(output).status().unwrap().code()
        };
        assert_eq!(run(File::open(&program).unwrap().into()), Some(3));
        assert_eq!(run(Stdio::null()), Some(4));
    }

    #[test]
    fn the_environment_line_has_picards_shape() {
        let line = executing_as("Version:3.5.0").unwrap();
        let (_, rest) = line.split_once("] Executing as ").unwrap();
        assert!(rest.contains('@') && rest.contains(" on Linux "));
        assert!(rest.ends_with("Provider GCS is available; Picard version: Version:3.5.0"));
    }
}
