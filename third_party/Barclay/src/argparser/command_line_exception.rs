//! Diagnostic classes for the named argument parser in Barclay 5.0.0.
use std::fmt;

#[derive(Debug, Clone, Eq, PartialEq)]
pub struct CommandLineException {
    pub class_name: &'static str,
    pub message: String,
}

impl CommandLineException {
    pub(crate) fn new(message: String) -> Self {
        Self {
            class_name: "org.broadinstitute.barclay.argparser.CommandLineException",
            message,
        }
    }

    pub(crate) fn bad_value(message: String) -> Self {
        Self {
            class_name: "org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue",
            message,
        }
    }

    pub(crate) fn illegal(message: String) -> Self {
        Self::bad_value(format!("Illegal argument value: {message}"))
    }

    pub(crate) fn missing(name: &str) -> Self {
        Self {
            class_name: "org.broadinstitute.barclay.argparser.CommandLineException$MissingArgument",
            message: format!("Argument {name} was missing: Argument '{name}' is required"),
        }
    }
}

impl fmt::Display for CommandLineException {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for CommandLineException {}
