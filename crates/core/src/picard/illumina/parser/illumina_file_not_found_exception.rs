//! Port of picard/illumina/parser/IlluminaFileNotFoundException.java.
#![allow(non_snake_case)]

use super::illumina_file_map::FileRef;
pub use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::{fmt, sync::Arc};

#[derive(Debug)]
pub struct IlluminaFileNotFoundException {
    pub file: Option<FileRef>,
    message: Option<Arc<JStr>>,
    // Throwable(String) allows one later initCause call. Passing a cause
    // explicitly, even a null one, disables that operation.
    cause: Option<Option<Arc<JavaException>>>,
}

impl IlluminaFileNotFoundException {
    pub const CLASS: &'static str = "picard.illumina.parser.IlluminaFileNotFoundException";

    pub fn new(file: Option<FileRef>, message: Option<Arc<JStr>>) -> Self {
        Self {
            file,
            message,
            cause: None,
        }
    }

    pub fn with_cause(
        file: Option<FileRef>,
        message: Option<Arc<JStr>>,
        throwable: Option<Arc<JavaException>>,
    ) -> Self {
        Self {
            file,
            message,
            cause: Some(throwable),
        }
    }

    pub fn getMessage(&self) -> Option<&Arc<JStr>> {
        self.message.as_ref()
    }

    pub fn getCause(&self) -> Option<&Arc<JavaException>> {
        self.cause.as_ref().and_then(Option::as_ref)
    }

    pub fn initCause(&mut self, cause: Option<Arc<JavaException>>) -> JResult<&mut Self> {
        if self.cause.is_some() {
            let mut units: Vec<u16> = "Can't overwrite cause with ".encode_utf16().collect();
            if let Some(c) = cause {
                units.extend(c.class.encode_utf16());
                if let Some(message) = &c.message {
                    units.extend(": ".encode_utf16());
                    units.extend_from_slice(message.as_units());
                }
            } else {
                units.extend("a null".encode_utf16());
            }
            return Err(JavaException {
                class: "java.lang.IllegalStateException",
                message: Some(JStr::from_units(units)),
            });
        }
        self.cause = Some(cause);
        Ok(self)
    }

    pub fn toString(&self) -> JStr {
        let mut units: Vec<u16> = Self::CLASS.encode_utf16().collect();
        if let Some(message) = &self.message {
            units.extend(": ".encode_utf16());
            units.extend_from_slice(message.as_units());
        }
        JStr::from_units(units)
    }
}

impl fmt::Display for IlluminaFileNotFoundException {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.toString().to_string_lossy())
    }
}

impl std::error::Error for IlluminaFileNotFoundException {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        self.getCause()
            .map(|e| e.as_ref() as &(dyn std::error::Error + 'static))
    }
}
