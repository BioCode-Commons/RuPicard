//! The class of every error, and what the JVM prints for an exception.
use ruhtsjdk::throwable::throwable as library_exception;
use rupicard_jdk::java::lang::throwable::{JavaException, ThrowableRef};
use std::{
    collections::BTreeSet,
    error::Error,
    io,
    sync::{Mutex, PoisonError},
};

use crate::helpers::exceptions::{codec_exception, parser_exception, system_error, throwable};

type Cause = dyn Error + 'static;
type Exception = (&'static str, Option<String>);

/// Errors that functions of RuHTSJDK return as a plain text, by the start of the text.
const TEXTS: &[(&str, &str)] = &[
    ("For input string: ", "java.lang.NumberFormatException"),
    (
        "Don't know how to convert a String to a ",
        "java.security.InvalidParameterException",
    ),
    (
        "Could not locate class with name ",
        "htsjdk.samtools.SAMException",
    ),
    (
        "Illegal state. Found following string in metrics file header: ",
        "htsjdk.samtools.SAMException",
    ),
    ("Error setting field ", "htsjdk.samtools.SAMException"),
    (
        "Could not get field with name ",
        "htsjdk.samtools.SAMException",
    ),
    (
        "Coordinate less than 1: ",
        "java.lang.IllegalArgumentException",
    ),
    (
        "Features added out of order: ",
        "java.lang.IllegalArgumentException",
    ),
    (
        "Failure getting reference bases for sequence ",
        "java.lang.IllegalArgumentException",
    ),
    (
        "Padding values must be ",
        "java.lang.IllegalArgumentException",
    ),
    (
        "Invalid reference index ",
        "java.lang.IllegalArgumentException",
    ),
    (
        "Invalid strand field: ",
        "java.lang.IllegalArgumentException",
    ),
    (
        "Illegal value. Must be ",
        "java.lang.IllegalArgumentException",
    ),
    (
        "Interval list file must contain header. ",
        "java.lang.IllegalStateException",
    ),
    (
        "Comparison method violates its general contract!",
        "java.lang.IllegalArgumentException",
    ),
    (
        "Error parsing text SAM file. ",
        "htsjdk.samtools.SAMFormatException",
    ),
];

/// The exception as the JVM prints it: `toString()`, then a line for each cause. There are no stack
/// frames, because RuPicard has none that correspond to Java's. The text of an error that carries
/// no Java class is returned as it is.
pub fn describe(error: &Cause) -> String {
    let Some(exception) = throwable(error).or_else(|| system_error(error)) else {
        return error.to_string();
    };
    let mut text = exception.to_string();
    let mut cause = exception.getCause();
    while let Some(error) = cause {
        text.push_str(&format!("\nCaused by: {error}"));
        cause = error.getCause();
    }
    text
}

/// `getMessage()` in a string concatenation: a missing message is `null`.
pub fn message(error: &Cause) -> String {
    match java_class(error) {
        Some((_, message)) => message.unwrap_or_else(|| "null".into()),
        None => error.to_string(),
    }
}

/// The class and message of an error. An error without a class here is printed as its text.
pub fn java_class(error: &Cause) -> Option<Exception> {
    if let Some(e) = error.downcast_ref::<io::Error>()
        && let Some(inner) = e.get_ref()
        && let Some(exception) = java_class(inner)
    {
        return Some(exception);
    }
    if let Some(e) = error.downcast_ref::<JavaException>() {
        return Some((e.class, e.message.as_ref().map(|m| m.to_string_lossy())));
    }
    let thrown = error.downcast_ref::<ThrowableRef>().cloned();
    let thrown = thrown.or_else(|| codec_exception(error.downcast_ref()?));
    if let Some(e) = thrown.or_else(|| parser_exception(error)) {
        return Some((e.class(), e.getMessage().map(|m| m.to_string_lossy())));
    }
    if let Some(e) = library_exception(error) {
        return Some((class_name(e.className()), e.getMessage()));
    }
    let text = error.to_string();
    let known = |(start, _): &&(&str, _)| text.starts_with(start);
    let class = TEXTS.iter().find(known)?.1;
    Some((class, Some(text)))
}
/// The library lends the names of its classes. There are few, and each is kept once.
fn class_name(name: &str) -> &'static str {
    static NAMES: Mutex<BTreeSet<&'static str>> = Mutex::new(BTreeSet::new());
    let mut names = NAMES.lock().unwrap_or_else(PoisonError::into_inner);
    if let Some(known) = names.get(name) {
        return known;
    }
    let name = name.to_owned().leak();
    names.insert(name);
    name
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::helpers::exceptions;
    use ruhtsjdk::htsjdk::samtools::{
        SAMException, SAMRecordError,
        util::{IOUtil, RuntimeIOException},
    };

    #[test]
    fn class_precedes_the_message_once() {
        let error = SAMRecordError::IllegalArgument("bad".into());
        assert_eq!(describe(&error), "java.lang.IllegalArgumentException: bad");
        let nested = io::Error::other(SAMException::withMessage("broken"));
        assert_eq!(describe(&nested), "htsjdk.samtools.SAMException: broken");
        assert_eq!(describe(&io::Error::other("plain")), "plain");
        let full = || io::Error::from_raw_os_error(28);
        let text = "java.io.IOException: No space left on device";
        assert_eq!(describe(&full()), text);
        assert_eq!(
            describe(&*exceptions::unchecked(
                "java.lang.RuntimeException",
                full().into()
            )),
            format!("java.lang.RuntimeException: {text}\nCaused by: {text}")
        );
        let null = exceptions::without_message("java.lang.NullPointerException");
        assert_eq!(describe(&null), "java.lang.NullPointerException");
    }
    #[test]
    fn a_wrapper_with_the_same_message_is_no_cause() {
        let inner = SAMException::withMessage("broken");
        let error = io::Error::other(RuntimeIOException::withMessageAndCause("broken", inner));
        assert_eq!(
            describe(&error),
            "htsjdk.samtools.util.RuntimeIOException: broken"
        );
        // `URI.create` is the exception to this.
        let text = "Illegal character in path at index 1: x y";
        assert_eq!(
            describe(&IOUtil::getPath("x y").unwrap_err()),
            format!(
                "java.lang.IllegalArgumentException: {text}\nCaused by: java.net.URISyntaxException: {text}"
            )
        );
    }
}
