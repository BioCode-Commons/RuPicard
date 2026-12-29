//! Port of picard/illumina/parser/IlluminaFileNotFoundException.java.
#![allow(non_snake_case)]

use super::illumina_file_map::FileRef;
pub use rupicard_jdk::java::lang::{j_str::JStr, throwable::JavaException};
use std::{fmt, sync::Arc};

#[derive(Debug)]
pub struct IlluminaFileNotFoundException {
    pub file: Option<FileRef>,
    message: Option<Arc<JStr>>,
    cause: Option<Arc<JavaException>>,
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
            cause: throwable,
        }
    }

    pub fn getMessage(&self) -> Option<&Arc<JStr>> {
        self.message.as_ref()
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
        self.cause
            .as_deref()
            .map(|e| e as &(dyn std::error::Error + 'static))
    }
}
