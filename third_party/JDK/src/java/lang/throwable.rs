// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j1; relicensed MIT by the owner for RuPicard.
//! Java exceptions as values.
//!
//! A [`JavaException`] carries what a Java caller can observe: the binary
//! class name and `getMessage()`. Stack traces are not modelled.
#![allow(non_snake_case)]

use std::fmt;

use super::j_str::JStr;

/// A Java exception value: class name and `getMessage()` (which may be null).
#[derive(Clone, PartialEq, Eq, Hash)]
pub struct JavaException {
    /// Binary class name, e.g. `java.lang.NumberFormatException`.
    pub class: &'static str,
    /// Exactly `getMessage()`; `None` is a null message.
    pub message: Option<JStr>,
}

/// Result of a Java operation that may throw.
pub type JResult<T> = Result<T, JavaException>;

pub(crate) const NUMBER_FORMAT_EXCEPTION: &str = "java.lang.NumberFormatException";
pub(crate) const STRING_INDEX_OUT_OF_BOUNDS_EXCEPTION: &str =
    "java.lang.StringIndexOutOfBoundsException";
pub(crate) const NULL_POINTER_EXCEPTION: &str = "java.lang.NullPointerException";
pub(crate) const NO_SUCH_ELEMENT_EXCEPTION: &str = "java.util.NoSuchElementException";

impl JavaException {
    pub(crate) fn new(class: &'static str, message: impl Into<JStr>) -> Self {
        JavaException {
            class,
            message: Some(message.into()),
        }
    }

    pub(crate) fn number_format(message: impl Into<JStr>) -> Self {
        Self::new(NUMBER_FORMAT_EXCEPTION, message)
    }

    /// `NumberFormatException: For input string: "<s>"`, plus
    /// ` under radix <r>` when `radix != 10` (the integer parsers' form).
    #[allow(clippy::collapsible_if)] // imported code kept as verified; see status/B4J.md
    pub(crate) fn for_input_string(s: &JStr, radix: Option<i32>) -> Self {
        let mut m = JStr::from("For input string: \"");
        m.push_jstr(s);
        m.push_str("\"");
        if let Some(r) = radix {
            if r != 10 {
                m.push_str(" under radix ");
                m.push_str(&r.to_string());
            }
        }
        Self::number_format(m)
    }
}

impl fmt::Debug for JavaException {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.message {
            Some(m) => write!(f, "{}: {:?}", self.class, m),
            None => write!(f, "{}", self.class),
        }
    }
}

/// Java `Throwable.toString()`: `class` or `class: message`.
impl fmt::Display for JavaException {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.message {
            Some(m) => write!(f, "{}: {}", self.class, m),
            None => write!(f, "{}", self.class),
        }
    }
}

impl std::error::Error for JavaException {}

/// The crate's error: an operation whose stock behaviour rupicard-jdk does not reproduce.
///
/// It is a strict failure, never a Java exception: the command layer maps it to exit 70 (internal
/// error), and the command gate requires [`JdkUnsupported::occurrences`] to stay 0 over the case
/// corpus (L19.2). Java exceptions that rupicard-jdk does reproduce are [`JavaException`] values.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum JdkUnsupported {
    /// A `java.util.HashMap` or `HashSet` bin would become a tree bin. Iteration order inside a
    /// tree bin is not modelled; JVM replay is B4's (L19.2). The map stays failed for good:
    /// `clear()` does not reset it, and every later operation on it returns this error.
    Treeify,
    /// `String.join` would build a string whose compact-string byte length (code units, times 2
    /// if any unit is above U+00FF) exceeds `Integer.MAX_VALUE - 2`. Stock Java 17 throws
    /// `OutOfMemoryError` there whatever the heap ("Requested string length exceeds VM limit"
    /// above `Integer.MAX_VALUE`, "Requested array size exceeds VM limit" at the last two
    /// lengths); the JVM's text and stack are not reproduced.
    StringTooLong,
}

impl JdkUnsupported {
    /// The process exit status the command layer uses for this error (internal error).
    pub const EXIT_STATUS: i32 = 70;

    pub(crate) fn raise(self) -> Self {
        self
    }
}

impl fmt::Display for JdkUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            JdkUnsupported::Treeify => {
                write!(
                    f,
                    "rupicard-jdk: a HashMap/HashSet bin would treeify (L19.2)"
                )
            }
            JdkUnsupported::StringTooLong => write!(
                f,
                "rupicard-jdk: String.join result exceeds the JVM string length limit"
            ),
        }
    }
}

impl std::error::Error for JdkUnsupported {}

// Shared throwable identity is required when a caller observes a nested
// cause or initializes the cause after constructing an exception.
use std::sync::Arc;

#[derive(Clone, Debug)]
pub struct ThrowableRef(Arc<ThrowableState>);

#[derive(Debug)]
struct ThrowableState {
    class: &'static str,
    message: Option<Arc<JStr>>,
}

impl ThrowableRef {
    pub fn message(class: &'static str, message: Option<Arc<JStr>>) -> Self {
        Self(Arc::new(ThrowableState { class, message }))
    }

    pub fn with_cause(
        class: &'static str,
        message: Option<Arc<JStr>>,
        _cause: Option<Self>,
    ) -> Self {
        Self::message(class, message)
    }

    pub fn class(&self) -> &'static str {
        self.0.class
    }

    pub fn getMessage(&self) -> Option<Arc<JStr>> {
        self.0.message.clone()
    }

    pub fn toString(&self) -> JStr {
        let mut text = JStr::from(self.class());
        if let Some(message) = self.0.message.as_ref() {
            text.push_str(": ");
            text.push_jstr(message);
        }
        text
    }

    pub fn as_exception(&self) -> JavaException {
        JavaException {
            class: self.class(),
            message: self.0.message.as_deref().cloned(),
        }
    }
}
