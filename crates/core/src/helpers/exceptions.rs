//! The only place where exceptions are made: a class, a message and a cause.
//!
//! [`ThrowableRef`] is the error at the boundary of a command. `JavaException` has no cause and
//! converts into it. The text of a message never holds the name of a class or a cause; the printer
//! in `helpers/uncaught.rs` adds both.
use crate::helpers::uncaught::java_class;
use crate::picard::util::{
    abstract_input_parser::ParseError, delimited_text_file_with_header_iterator::HeaderError,
};
use ruhtsjdk::{
    htsjdk::samtools::{SAMException, SAMRecord, SAMRecordError, util::SortingError},
    throwable::Throwable,
};
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JavaException, ThrowableRef},
};
use std::{error::Error, io, path::Path, sync::Arc};

/// The result of an operation that may throw an exception with a cause.
pub type Outcome<T = ()> = Result<T, ThrowableRef>;

pub fn error(class: &'static str, message: impl Into<JStr>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into()),
    }
}
/// The same for functions whose exceptions can have a cause.
pub fn raised(class: &'static str, message: impl Into<JStr>) -> ThrowableRef {
    error(class, message).into()
}
pub fn without_message(class: &'static str) -> JavaException {
    JavaException {
        class,
        message: None,
    }
}
/// A null reference was used. The JVM's message names the call and the variable.
pub fn null(message: impl Into<JStr>) -> JavaException {
    error("java.lang.NullPointerException", message)
}
/// An array of this length was read or written at a wrong index.
pub fn bounds(index: i32, length: usize) -> JavaException {
    error(
        "java.lang.ArrayIndexOutOfBoundsException",
        format!("Index {index} out of bounds for length {length}"),
    )
}
pub fn illegal_argument(message: impl Into<JStr>) -> JavaException {
    error("java.lang.IllegalArgumentException", message)
}
pub fn picard_error(message: impl Into<JStr>) -> JavaException {
    error("picard.PicardException", message)
}
pub fn record_error(e: SAMRecordError) -> JavaException {
    JavaException {
        class: Throwable::className(&e),
        message: Throwable::getMessage(&e).map(Into::into),
    }
}
/// `record_error` the other way round, for a filter of Picard that RuHTSJDK calls: the exceptions
/// that a getter of a record throws keep their class. Any other one becomes an
/// `IllegalArgumentException` that names it.
pub fn as_record_error(e: JavaException) -> SAMRecordError {
    let message = |e: JavaException| e.message.map(|m| m.to_string()).unwrap_or_default();
    match e.class {
        "java.lang.ArrayIndexOutOfBoundsException" => SAMRecordError::Index(message(e)),
        "java.lang.NegativeArraySizeException" => SAMRecordError::NegativeArraySize(message(e)),
        "java.lang.NullPointerException" => SAMRecordError::NullPointer(message(e)),
        "java.lang.StringIndexOutOfBoundsException" => SAMRecordError::StringIndex(message(e)),
        "htsjdk.samtools.SAMFormatException" => SAMRecordError::Format(message(e)),
        _ => SAMRecordError::IllegalArgument(e.to_string()),
    }
}
/// An exception of RuHTSJDK with its causes.
pub fn library_error(e: impl Error + 'static) -> ThrowableRef {
    of(&e)
}

// Equivalence: EQP-SAM-ERRORS
/// The failures of `SAMRecord.hashCode()`, which decodes the record and its tags. For code that
/// finds records in a list where Picard has a HashMap or a HashSet.
pub fn check_hash_code(record: &SAMRecord) -> Result<(), JavaException> {
    record.check_fields().map_err(record_error)
}

/// `new C(message, cause)`. A cause without a known Java class is left out.
pub fn caused(exception: JavaException, cause: impl Into<Box<dyn Error>>) -> ThrowableRef {
    let cause = as_cause(&*cause.into());
    let message = exception.message.map(Arc::new);
    ThrowableRef::with_cause(exception.class, message, cause)
}
fn as_cause(cause: &(dyn Error + 'static)) -> Option<ThrowableRef> {
    throwable(cause).or_else(|| {
        let cause = cause.downcast_ref::<io::Error>()?;
        Some(error("java.io.IOException", reason(cause)).into())
    })
}
/// `catch (IOException e) { throw new RuntimeException(e); }`, for the given class. Only a bare error
/// of the operating system is such an exception here, all others pass.
pub fn unchecked(class: &'static str, error: Box<dyn Error>) -> Box<dyn Error> {
    match system_error(&*error) {
        Some(cause) => caused(self::error(class, cause.toString()), cause).into(),
        None => error,
    }
}
/// `new RuntimeIOException(cause)`, whose message is the class and the message of the cause.
pub fn runtime_io(cause: impl Into<Box<dyn Error>>) -> ThrowableRef {
    runtime_io_of(&*cause.into())
}
/// The same for a borrowed cause.
pub fn runtime_io_of(cause: &(dyn Error + 'static)) -> ThrowableRef {
    let cause = as_cause(cause).unwrap_or_else(|| of(cause));
    let class = "htsjdk.samtools.util.RuntimeIOException";
    caused(error(class, cause.toString()), cause)
}

/// Any error as an exception with its causes. Java has no error without a class: the general one
/// stands for a class that is not known.
pub fn of(error: &(dyn Error + 'static)) -> ThrowableRef {
    let unknown = || self::error("java.lang.RuntimeException", error.to_string());
    throwable(error).unwrap_or_else(|| unknown().into())
}
/// `error.getClass().getName()`, if the class is known. A command decides by the class, never by
/// the text of an error.
pub fn class_of(error: &(dyn Error + 'static)) -> Option<&'static str> {
    java_class(error).map(|(class, _)| class)
}
/// `error instanceof C`: what `catch (C e)` takes. A system error is an `IOException`.
pub fn is_instance(error: &(dyn Error + 'static), class: &str) -> bool {
    match class_of(error) {
        Some(own) => is_subclass(own, class),
        None => error.is::<io::Error>() && is_subclass("java.io.IOException", class),
    }
}
/// `C.class.isAssignableFrom(own)`.
pub fn is_subclass(own: &str, class: &str) -> bool {
    own == class || superclass(own).is_some_and(|parent| is_subclass(parent, class))
}
/// The documented superclass of the exceptions that Picard, HTSJDK and the JDK throw here.
fn superclass(class: &str) -> Option<&'static str> {
    Some(match class {
        "java.lang.Throwable" => return None,
        "java.lang.Exception" | "java.lang.Error" => "java.lang.Throwable",
        "java.lang.RuntimeException"
        | "java.lang.InterruptedException"
        | "java.lang.ReflectiveOperationException"
        | "java.io.IOException"
        | "java.net.URISyntaxException"
        | "java.text.ParseException"
        | "java.util.concurrent.ExecutionException"
        | "java.util.zip.DataFormatException"
        | "javax.script.ScriptException" => "java.lang.Exception",
        "java.lang.NumberFormatException"
        | "java.nio.file.InvalidPathException"
        | "java.security.InvalidParameterException"
        | "java.util.IllegalFormatException"
        | "java.util.regex.PatternSyntaxException" => "java.lang.IllegalArgumentException",
        "java.util.UnknownFormatConversionException" => "java.util.IllegalFormatException",
        "java.nio.InvalidMarkException" | "java.util.concurrent.CancellationException" => {
            "java.lang.IllegalStateException"
        }
        "java.lang.ArrayIndexOutOfBoundsException"
        | "java.lang.StringIndexOutOfBoundsException" => "java.lang.IndexOutOfBoundsException",
        "java.lang.ClassNotFoundException"
        | "java.lang.NoSuchFieldException"
        | "java.lang.NoSuchMethodException"
        | "java.lang.reflect.InvocationTargetException" => "java.lang.ReflectiveOperationException",
        "java.io.EOFException"
        | "java.io.FileNotFoundException"
        | "java.io.InterruptedIOException"
        | "java.io.SyncFailedException"
        | "java.net.MalformedURLException"
        | "java.net.ProtocolException"
        | "java.net.SocketException"
        | "java.net.UnknownHostException"
        | "java.nio.channels.ClosedChannelException"
        | "java.nio.charset.CharacterCodingException"
        | "java.nio.file.FileSystemException"
        | "java.util.zip.ZipException"
        | "javax.net.ssl.SSLException" => "java.io.IOException",
        "java.net.ConnectException" => "java.net.SocketException",
        "java.net.SocketTimeoutException" => "java.io.InterruptedIOException",
        "java.nio.charset.MalformedInputException" => "java.nio.charset.CharacterCodingException",
        "java.nio.file.AccessDeniedException" | "java.nio.file.NoSuchFileException" => {
            "java.nio.file.FileSystemException"
        }
        "java.lang.OutOfMemoryError" | "java.lang.StackOverflowError" => {
            "java.lang.VirtualMachineError"
        }
        "java.lang.NoClassDefFoundError" | "java.lang.ExceptionInInitializerError" => {
            "java.lang.LinkageError"
        }
        "htsjdk.samtools.FileTruncatedException"
        | "htsjdk.samtools.SAMFormatException"
        | "htsjdk.samtools.SamFileValidator$MaxOutputExceededException"
        | "htsjdk.samtools.cram.CRAMException"
        | "htsjdk.samtools.util.DateParser$InvalidDateException"
        | "htsjdk.samtools.util.RuntimeEOFException"
        | "htsjdk.samtools.util.RuntimeIOException"
        | "htsjdk.samtools.util.SequenceUtil$SequenceListsDifferException" => {
            "htsjdk.samtools.SAMException"
        }
        "picard.annotation.AnnotationException"
        | "picard.illumina.parser.IlluminaFileNotFoundException" => "picard.PicardException",
        _ if class.starts_with("htsjdk.tribble.TribbleException$") => {
            "htsjdk.tribble.TribbleException"
        }
        _ if class.ends_with("Error") => "java.lang.Error",
        _ => "java.lang.RuntimeException",
    })
}
/// The same as [`of`], if the class is known.
pub fn throwable(error: &(dyn Error + 'static)) -> Option<ThrowableRef> {
    if let Some(error) = error.downcast_ref::<ThrowableRef>() {
        return Some(error.clone());
    }
    if let Some(error) = error.downcast_ref().and_then(codec_exception) {
        return Some(error);
    }
    if let Some(error) = parser_exception(error) {
        return Some(error);
    }
    let (class, message) = java_class(error)?;
    let cause = cause(error, class, message.as_deref());
    let message = message.map(|text| Arc::new(text.as_str().into()));
    Some(ThrowableRef::with_cause(class, message, cause))
}

/// `getCause()`. An error of RuHTSJDK often wraps another one with the same message: that is one
/// exception in Java. An `IOException` is always a cause of its own, and so is the exception with
/// which `URI.create` fails.
fn cause(
    error: &(dyn Error + 'static),
    class: &str,
    message: Option<&str>,
) -> Option<ThrowableRef> {
    let mut source = error.source();
    while let Some(inner) = source {
        let known = java_class(inner);
        let is_io = |class| is_subclass(class, "java.io.IOException");
        let own = |inner| is_io(inner) || inner == "java.net.URISyntaxException";
        let own = !is_io(class) && known.as_ref().is_some_and(|(inner, _)| own(inner));
        let text = known.map_or_else(|| Some(inner.to_string()), |(_, text)| text);
        if own || text.as_deref() != message {
            return throwable(inner)
                .or_else(|| system_error(inner))
                .or_else(|| named_by(message?, &inner.to_string()));
        }
        source = inner.source();
    }
    None
}
/// `new RuntimeIOException(cause)` has the class and the text of its cause as its message.
fn named_by(message: &str, cause: &str) -> Option<ThrowableRef> {
    let rest = message.strip_prefix("java.io.IOException: ")?;
    (rest == cause).then(|| self::error("java.io.IOException", rest).into())
}
/// An error of the operating system. Java's classes and texts for them name the path, which is not
/// known here.
pub(super) fn system_error(error: &(dyn Error + 'static)) -> Option<ThrowableRef> {
    let error = error.downcast_ref::<io::Error>()?;
    error.raw_os_error()?;
    Some(self::error("java.io.IOException", reason(error)).into())
}
/// The reason of an error of the operating system, without the number that Rust adds.
pub fn reason(error: &io::Error) -> String {
    let text = error.to_string();
    text.split(" (os error ").next().unwrap_or(&text).into()
}

/// The exception of a sorting collection. One that its codec throws is not wrapped.
pub fn sorting_error(error: SortingError) -> ThrowableRef {
    codec_exception(&error).unwrap_or_else(|| of(&error))
}
/// The exception that a codec threw while its sorting collection wrote or read a file.
pub(super) fn codec_exception(error: &SortingError) -> Option<ThrowableRef> {
    let SortingError::RuntimeIOException(error) = error else {
        return None;
    };
    let error = error.get_ref()?;
    let thrown = error.downcast_ref::<ThrowableRef>().cloned();
    thrown.or_else(|| Some(error.downcast_ref::<JavaException>()?.clone().into()))
}

/// The exception of a reader of tables.
pub(super) fn parser_exception(error: &(dyn Error + 'static)) -> Option<ThrowableRef> {
    let parser = error.downcast_ref().map(ParseError::exception);
    parser.or_else(|| error.downcast_ref().map(HeaderError::exception))
}

/// The error of Java's file streams when a file cannot be opened.
pub fn file_not_found(path: impl AsRef<Path>, error: &io::Error) -> JavaException {
    use io::ErrorKind::*;
    // RuHTSJDK keeps the kind of an error, but not always its text.
    let reason = match error.kind() {
        NotFound => "No such file or directory".into(),
        PermissionDenied => "Permission denied".into(),
        IsADirectory => "Is a directory".into(),
        NotADirectory => "Not a directory".into(),
        InvalidFilename => "File name too long".into(),
        _ => reason(error),
    };
    let message = format!("{} ({reason})", path.as_ref().display());
    self::error("java.io.FileNotFoundException", message)
}
/// `new FileInputStream(file)`, which refuses a directory.
pub fn file_input_stream(path: impl AsRef<Path>) -> Result<std::fs::File, JavaException> {
    let path = path.as_ref();
    let open = || {
        let file = std::fs::File::open(path)?;
        if file.metadata()?.is_dir() {
            return Err(io::ErrorKind::IsADirectory.into());
        }
        Ok(file)
    };
    open().map_err(|e| file_not_found(path, &e))
}
/// The error of `java.nio.file.Files` when a file cannot be opened.
pub fn nio_file(path: &str, error: &io::Error) -> JavaException {
    match error.kind() {
        io::ErrorKind::NotFound => self::error("java.nio.file.NoSuchFileException", path),
        io::ErrorKind::PermissionDenied => self::error("java.nio.file.AccessDeniedException", path),
        _ => self::error(
            "java.nio.file.FileSystemException",
            format!("{path}: {}", reason(error)),
        ),
    }
}
/// The error of a SAM reader for an input that cannot be opened. Without permission it fails in
/// `java.nio.file.Files`, or in FileInputStream if `probed_by_nio` is false.
pub fn assert_file_opens(path: &str, probed_by_nio: bool) -> Result<(), ThrowableRef> {
    // Not every name is opened here: a pipe can be opened only once.
    if ruhtsjdk::htsjdk::samtools::util::IOUtil::assertFileIsReadable(path).is_ok() {
        return Ok(());
    }
    let error = match std::fs::File::open(path) {
        Ok(_) => io::Error::from(io::ErrorKind::IsADirectory),
        Err(error) => error,
    };
    let cause = match error.kind() {
        io::ErrorKind::PermissionDenied if probed_by_nio && Path::new(path).is_file() => {
            nio_file(path, &error)
        }
        _ => file_not_found(path, &error),
    };
    let wrapped = self::error("htsjdk.samtools.util.RuntimeIOException", cause.to_string());
    Err(caused(wrapped, cause))
}
/// The error of `MetricsFile.write(File)`. RuHTSJDK returns the text without the class and cause.
pub fn metrics_file(path: impl AsRef<Path>, error: io::Error) -> ThrowableRef {
    if let Some(known) = throwable(&error) {
        return known;
    }
    let path = path.as_ref();
    let absolute = ruhtsjdk::htsjdk::samtools::util::IOUtil::absolutePath(path)
        .unwrap_or_else(|_| path.to_owned());
    let message = format!("Could not write metrics to file: {}", absolute.display());
    let exception = self::error("htsjdk.samtools.SAMException", message);
    caused(exception, file_not_found(path, &error))
}

/// Some functions of RuHTSJDK return an `io::Error` with a text where HTSJDK
/// throws SAMException. An error of the operating system has no such payload.
pub fn sam_exception(error: io::Error) -> Box<dyn Error> {
    match error.get_ref() {
        Some(inner) if java_class(inner).is_none() => {
            Box::new(SAMException::withMessage(error.to_string()))
        }
        _ => error.into(),
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::helpers::uncaught::describe;

    /// The start of a gzip file that holds `text`. HTSJDK reads the text and fails at its end with an
    /// exception that has a cause.
    pub(crate) fn gzip_without_end(text: &str) -> Vec<u8> {
        let mut file = vec![0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 255];
        // Stored blocks, none of which is marked as the last one.
        for part in text.as_bytes().chunks(60_000) {
            let length = part.len() as u16;
            file.push(0);
            file.extend(length.to_le_bytes());
            file.extend((!length).to_le_bytes());
            file.extend(part);
        }
        file
    }

    #[test]
    fn a_filter_hands_on_the_exception_of_a_getter() {
        for class in [
            "java.lang.ArrayIndexOutOfBoundsException",
            "java.lang.NegativeArraySizeException",
            "java.lang.NullPointerException",
            "java.lang.StringIndexOutOfBoundsException",
            "htsjdk.samtools.SAMFormatException",
        ] {
            let there = as_record_error(error(class, "Index 87 out of bounds for length 87"));
            let back = record_error(there);
            assert_eq!(back.class, class);
            assert_eq!(
                back.message.unwrap().to_string(),
                "Index 87 out of bounds for length 87"
            );
        }
        let other = record_error(as_record_error(picard_error("x")));
        assert_eq!(other.class, "java.lang.IllegalArgumentException");
        assert_eq!(
            other.message.unwrap().to_string(),
            "picard.PicardException: x"
        );
    }

    #[test]
    fn a_catch_takes_subclasses() {
        let number = error("java.lang.NumberFormatException", "x");
        for class in ["IllegalArgumentException", "RuntimeException", "Exception"] {
            assert!(is_instance(&number, &format!("java.lang.{class}")));
        }
        assert!(!is_instance(&number, "java.io.IOException"));
        let missing = io::Error::from(io::ErrorKind::NotFound);
        assert!(is_instance(&missing, "java.io.IOException"));
        let sam = io::Error::other(SAMException::withMessage("a runtime exception"));
        assert!(!is_instance(&sam, "java.io.IOException"));
        assert!(!is_subclass(
            "java.lang.OutOfMemoryError",
            "java.lang.Exception"
        ));
    }

    #[test]
    fn a_sorting_collection_does_not_wrap_an_exception_of_its_codec() {
        let codec = || SortingError::RuntimeIOException(io::Error::other(picard_error("codec")));
        assert_eq!(
            describe(&sorting_error(codec())),
            "picard.PicardException: codec"
        );
        assert_eq!(describe(&codec()), "picard.PicardException: codec");
        let end = caused(
            picard_error("codec"),
            without_message("java.io.EOFException"),
        );
        let end = SortingError::RuntimeIOException(io::Error::other(end));
        let expected = "picard.PicardException: codec\nCaused by: java.io.EOFException";
        assert_eq!(describe(&end), expected);
        assert_eq!(describe(&sorting_error(end)), expected);
        let disk = SortingError::RuntimeIOException(io::Error::other("disk"));
        assert_eq!(
            sorting_error(disk).class(),
            "htsjdk.samtools.util.RuntimeIOException"
        );
    }

    #[test]
    fn an_io_exception_with_the_same_message_is_a_cause() {
        let inner = || error("java.io.IOException", "x");
        let wrap = |class| {
            let outer = error(class, "x");
            describe(&caused(outer, inner()))
        };
        assert_eq!(wrap("y.Z"), "y.Z: x\nCaused by: java.io.IOException: x");
        // Wrapped by the library: an exception with a cause, and an io::Error around an exception.
        let sam = SAMException::withMessageAndCause("x", inner());
        let sam = io::Error::other(io::Error::other(sam));
        assert_eq!(
            describe(&sam),
            "htsjdk.samtools.SAMException: x\nCaused by: java.io.IOException: x"
        );
        // A subclass as well: the text of both is the path.
        let denied = || error("java.nio.file.AccessDeniedException", "x");
        let sam = SAMException::withMessageAndCause("x", denied());
        assert_eq!(
            describe(&sam),
            "htsjdk.samtools.SAMException: x\nCaused by: java.nio.file.AccessDeniedException: x"
        );
        let twice = SAMException::withMessageAndCause("x", SAMException::withMessage("x"));
        assert_eq!(describe(&twice), "htsjdk.samtools.SAMException: x");
    }

    #[test]
    fn a_cause_keeps_its_class_and_its_own_causes() {
        let trace = |cause: Box<dyn Error>| describe(&caused(picard_error("outer"), cause));
        let end = |text: &str| format!("picard.PicardException: outer{text}");
        let known = error("java.io.EOFException", "short");
        let expected = end("\nCaused by: java.io.EOFException: short");
        assert_eq!(trace(known.into()), expected);
        let disk = io::Error::other("disk");
        let expected = end("\nCaused by: java.io.IOException: disk");
        assert_eq!(trace(disk.into()), expected);
        assert_eq!(trace("no class".into()), end(""));
        let nested = caused(without_message("a.B"), SAMException::withMessage("inner"));
        assert_eq!(
            trace(nested.into()),
            end("\nCaused by: a.B\nCaused by: htsjdk.samtools.SAMException: inner")
        );
    }
}
