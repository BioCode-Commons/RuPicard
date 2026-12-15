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

/// The operation is outside the clean-room scope and must be done by the JVM
/// (regex, non-ASCII case mapping, floating-point formatting and so on).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct NeedsJvm(pub &'static str);

pub const NUMBER_FORMAT_EXCEPTION: &str = "java.lang.NumberFormatException";
pub const ARITHMETIC_EXCEPTION: &str = "java.lang.ArithmeticException";
pub const STRING_INDEX_OUT_OF_BOUNDS_EXCEPTION: &str = "java.lang.StringIndexOutOfBoundsException";
pub const ILLEGAL_ARGUMENT_EXCEPTION: &str = "java.lang.IllegalArgumentException";
pub const NULL_POINTER_EXCEPTION: &str = "java.lang.NullPointerException";
pub const OUT_OF_MEMORY_ERROR: &str = "java.lang.OutOfMemoryError";

impl JavaException {
    pub fn new(class: &'static str, message: impl Into<JStr>) -> Self {
        JavaException {
            class,
            message: Some(message.into()),
        }
    }

    pub fn without_message(class: &'static str) -> Self {
        JavaException {
            class,
            message: None,
        }
    }

    pub fn number_format(message: impl Into<JStr>) -> Self {
        Self::new(NUMBER_FORMAT_EXCEPTION, message)
    }

    pub fn arithmetic(message: impl Into<JStr>) -> Self {
        Self::new(ARITHMETIC_EXCEPTION, message)
    }

    /// `NumberFormatException: For input string: "<s>"`, plus
    /// ` under radix <r>` when `radix != 10` (the integer parsers' form).
    #[allow(clippy::collapsible_if)] // imported code kept as verified; see status/B4J.md
    pub fn for_input_string(s: &JStr, radix: Option<i32>) -> Self {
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

    /// `getMessage()` as a Rust string (lossy for lone surrogates).
    pub fn message_lossy(&self) -> Option<String> {
        self.message.as_ref().map(|m| m.to_string_lossy())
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

impl fmt::Display for NeedsJvm {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "operation needs the JVM: {}", self.0)
    }
}

impl std::error::Error for NeedsJvm {}
