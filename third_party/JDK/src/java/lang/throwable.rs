// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j1; relicensed MIT by the owner for RuPicard.
//! Java exceptions as values.
//!
//! A [`JavaException`] carries what a Java caller can observe: the binary
//! class name and `getMessage()`. Stack traces are not modelled.
#![allow(non_snake_case)]

use std::fmt;
use std::sync::RwLock;
use std::sync::atomic::{AtomicU64, Ordering};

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
pub(crate) const ARITHMETIC_EXCEPTION: &str = "java.lang.ArithmeticException";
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

    pub(crate) fn arithmetic(message: impl Into<JStr>) -> Self {
        Self::new(ARITHMETIC_EXCEPTION, message)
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
    const ALL: [JdkUnsupported; 2] = [JdkUnsupported::Treeify, JdkUnsupported::StringTooLong];

    fn slot(self) -> usize {
        match self {
            JdkUnsupported::Treeify => 0,
            JdkUnsupported::StringTooLong => 1,
        }
    }

    /// A stable name for evidence records.
    pub fn name(self) -> &'static str {
        match self {
            JdkUnsupported::Treeify => "treeify",
            JdkUnsupported::StringTooLong => "string-too-long",
        }
    }

    /// How many times this process hit the condition (each event counts once; later refusals by
    /// an already failed map do not). The command gate's evidence: it must be 0 on every case.
    pub fn occurrences(self) -> u64 {
        OCCURRENCES[self.slot()].load(Ordering::SeqCst)
    }

    /// Every kind with its count, for an evidence record.
    pub fn all_occurrences() -> Vec<(&'static str, u64)> {
        Self::ALL
            .iter()
            .map(|k| (k.name(), k.occurrences()))
            .collect()
    }

    /// Records one event: bumps the counter, calls the evidence hook, returns the error.
    pub(crate) fn raise(self) -> Self {
        OCCURRENCES[self.slot()].fetch_add(1, Ordering::SeqCst);
        let hook = match EVIDENCE_HOOK.read() {
            Ok(h) => *h,
            Err(p) => *p.into_inner(),
        };
        if let Some(h) = hook {
            h(self);
        }
        self
    }
}

static OCCURRENCES: [AtomicU64; 2] = [AtomicU64::new(0), AtomicU64::new(0)];
static EVIDENCE_HOOK: RwLock<Option<fn(JdkUnsupported)>> = RwLock::new(None);

/// Installs (or, with `None`, removes) the function called at every [`JdkUnsupported`] event, so
/// that the command layer can write evidence before it exits with status 70.
pub fn set_evidence_hook(hook: Option<fn(JdkUnsupported)>) {
    match EVIDENCE_HOOK.write() {
        Ok(mut h) => *h = hook,
        Err(p) => *p.into_inner() = hook,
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
