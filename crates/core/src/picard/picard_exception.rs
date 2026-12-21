//! Port of `picard/PicardException.java` (owner: S0C).

use rupicard_jdk::java::lang::j_str::JStr;
pub use rupicard_jdk::java::lang::throwable::ThrowableRef;
use std::{ops::Deref, sync::Arc};

/// Native exception shared by the constructors and Picard subclasses.
#[derive(Clone, Debug)]
pub struct PicardException(pub(crate) ThrowableRef);

impl PicardException {
    pub fn new(message: Option<Arc<JStr>>) -> Self {
        Self(ThrowableRef::message(CLASS, message))
    }
    pub fn with_cause(message: Option<Arc<JStr>>, cause: Option<ThrowableRef>) -> Self {
        Self(ThrowableRef::with_cause(CLASS, message, cause))
    }
    pub fn as_throwable(&self) -> &ThrowableRef {
        &self.0
    }
}
impl Deref for PicardException {
    type Target = ThrowableRef;
    fn deref(&self) -> &ThrowableRef {
        self.as_throwable()
    }
}

// Compatibility entry points for commands that still use the transport.
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::token::Token;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime::{self, Arguments};

/// The class.
pub const CLASS: &str = "picard.PicardException";

/// `new <class>(message[, cause])` in Java, as a fault to return where stock
/// throws. `cause` is a live token. The texts of the new token are the object's
/// own.
pub fn throwable<T: Transport>(
    ch: &mut Channel<T>,
    class: &str,
    message: Option<&JavaString>,
    cause: Option<&Token>,
) -> Fault {
    raised(
        ch,
        class,
        match cause {
            None => Arguments::Message(message),
            Some(c) => Arguments::MessageAndCause(message, c.id),
        },
    )
}

/// `new <class>(cause)`: the constructor asks the cause for its `toString()`.
pub fn throwable_from<T: Transport>(ch: &mut Channel<T>, class: &str, cause: &Token) -> Fault {
    raised(ch, class, Arguments::Cause(cause.id))
}

fn raised<T: Transport>(ch: &mut Channel<T>, class: &str, arguments: Arguments<'_>) -> Fault {
    match runtime::new_throwable(ch, class, arguments) {
        Ok(t) => Fault::Thrown(t),
        Err(f) => f,
    }
}

/// `new PicardException(message)`.
pub fn picard_exception<T: Transport>(ch: &mut Channel<T>, message: &JavaString) -> Fault {
    throwable(ch, CLASS, Some(message), None)
}

/// `new PicardException(message, cause)`.
pub fn picard_exception_from<T: Transport>(
    ch: &mut Channel<T>,
    message: &JavaString,
    cause: &Token,
) -> Fault {
    throwable(ch, CLASS, Some(message), Some(cause))
}

use crate::helpers::hts_records::exception;
use crate::picard::util::abstract_input_parser::ParseError;
use rupicard_spi::bytes;
// Only the legacy manifest and annotation consumers still require translated faults.
pub(crate) fn parser_fault<T: Transport>(ch: &mut Channel<T>, error: ParseError) -> Fault {
    let (class, message) = match error {
        ParseError::NegativeWidth(width) => {
            return exception(
                ch,
                "java.lang.NegativeArraySizeException",
                Some(width.to_string()),
            );
        }
        ParseError::Open(path, _) => {
            return bytes::failed_io_util_open(ch, &JavaString::of(&path), false);
        }
        ParseError::EmptyInputs => (
            "java.lang.IllegalArgumentException",
            "At least one input must be specified.",
        ),
        ParseError::AlreadyIterating => (
            "java.lang.IllegalStateException",
            "iterator() method can only be called once, before thefirst call to hasNext()",
        ),
        ParseError::Exhausted => {
            return throwable(ch, "java.util.NoSuchElementException", None, None);
        }
        ParseError::Remove => (
            "java.lang.UnsupportedOperationException",
            "Remove() not supported.",
        ),
        ParseError::Wide {
            file,
            line,
            width,
            index,
        } => {
            let message = format!(
                "Unexpected number of elements found when parsing file {file}: {index}.  Expected a maximum of {width} elements per line:{line}"
            );
            let cause = format!("Index {width} out of bounds for length {width}");
            return match throwable(
                ch,
                "java.lang.ArrayIndexOutOfBoundsException",
                Some(&JavaString::of(&cause)),
                None,
            ) {
                Fault::Thrown(t) => picard_exception_from(ch, &JavaString::of(&message), &t),
                f => f,
            };
        }
        ParseError::Read(file, error) => {
            let io = throwable(
                ch,
                "java.io.IOException",
                Some(&JavaString::of(&error.to_string())),
                None,
            );
            let Fault::Thrown(t) = io else { return io };
            return match throwable_from(ch, "htsjdk.samtools.util.RuntimeIOException", &t) {
                Fault::Thrown(t) => picard_exception_from(
                    ch,
                    &JavaString::of(&format!("Error reading from file {file}")),
                    &t,
                ),
                f => f,
            };
        }
    };
    throwable(ch, class, Some(&JavaString::of(message)), None)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn null_cause_overload_is_already_initialized() {
        let value = PicardException::with_cause(None, None);
        let err = value.init_cause_checked(None).unwrap_err();
        assert_eq!(err.class(), "java.lang.IllegalStateException");
        assert_eq!(
            err.getMessage().unwrap().as_ref(),
            &JStr::from("Can't overwrite cause with a null")
        );
        assert!(err.getCause().unwrap().ptr_eq(&value));
    }
    #[test]
    fn cause_can_be_set_once_after_a_self_cause_failure() {
        let value = PicardException::new(None);
        let err = value
            .init_cause_checked(Some(value.as_throwable().clone()))
            .unwrap_err();
        assert_eq!(err.class(), "java.lang.IllegalArgumentException");
        assert!(value.initCause(None).unwrap().ptr_eq(&value));
        assert_eq!(
            value.initCause(None).unwrap_err().class,
            "java.lang.IllegalStateException"
        );
    }
    #[test]
    fn null_and_empty_messages_have_distinct_representations() {
        let null = PicardException::new(None);
        let empty = PicardException::new(Some(Arc::new(JStr::from(""))));
        assert_eq!(null.toString(), JStr::from("picard.PicardException"));
        assert_eq!(empty.toString(), JStr::from("picard.PicardException: "));
    }
}
