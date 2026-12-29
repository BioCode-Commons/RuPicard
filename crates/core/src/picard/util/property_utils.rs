//! Port of `picard/util/PropertyUtils.java` (owner: U-BASE).
//!
//! A class supplies the resource namespace. Resource names are passed through
//! verbatim, including a leading slash or a nonstandard extension.

use crate::helpers::exceptions;
use rupicard_jdk::java::lang::{j_str::JStr, throwable::ThrowableRef};
use rupicard_jdk::java::util::properties::LoadError;
pub use rupicard_jdk::java::util::properties::Properties;
use std::io;

pub trait PropertyStream: io::Read {
    fn close(&mut self) -> io::Result<()> {
        Ok(())
    }
}

impl<T: AsRef<[u8]>> PropertyStream for io::Cursor<T> {}
impl PropertyStream for std::fs::File {}
impl PropertyStream for &[u8] {}

pub trait ResourceLoader {
    fn get_resource_as_stream<'a>(
        &'a self,
        path: &JStr,
    ) -> Result<Option<Box<dyn PropertyStream + 'a>>, ThrowableRef>;
}

pub enum ResourceClass<'a> {
    Bootstrap,
    Loaded(&'a dyn ResourceLoader),
}

#[derive(Debug)]
pub struct PropertyFailure {
    pub thrown: ThrowableRef,
    pub suppressed: Vec<ThrowableRef>,
    pub cause_suppressed: Vec<ThrowableRef>,
}

fn exception(class: &'static str, msg: impl Into<JStr>) -> ThrowableRef {
    exceptions::error(class, msg).into()
}

fn io_failure(e: io::Error) -> ThrowableRef {
    exception("java.io.IOException", e.to_string())
}

impl PropertyFailure {
    fn plain(thrown: ThrowableRef) -> Self {
        Self {
            thrown,
            suppressed: vec![],
            cause_suppressed: vec![],
        }
    }

    fn wrap(path: &JStr, cause: ThrowableRef) -> Self {
        let mut msg = JStr::from("IOException loading properties file ");
        msg.push_jstr(path);
        Self::plain(exceptions::caused(
            exceptions::error("java.lang.RuntimeException", msg),
            cause,
        ))
    }
}

pub struct PropertyUtils;

impl PropertyUtils {
    #[allow(non_snake_case)]
    pub fn loadPropertiesFile(
        path: Option<&JStr>,
        clazz: Option<ResourceClass<'_>>,
    ) -> Result<Option<Properties>, PropertyFailure> {
        let path = path.ok_or_else(|| {
            PropertyFailure::plain(exception(
                "java.lang.IllegalArgumentException",
                "Null object is not allowed here.",
            ))
        })?;
        let loader = match clazz {
            Some(ResourceClass::Loaded(loader)) => loader,
            _ => {
                let detail = if clazz.is_none() {
                    "Cannot invoke \"java.lang.Class.getClassLoader()\" because \"clazz\" is null"
                } else {
                    "Cannot invoke \"java.lang.ClassLoader.getResourceAsStream(String)\" because the return value of \"java.lang.Class.getClassLoader()\" is null"
                };
                return Err(PropertyFailure::plain(exception(
                    "java.lang.NullPointerException",
                    detail,
                )));
            }
        };
        let mut stream = match loader.get_resource_as_stream(path) {
            Ok(Some(stream)) => stream,
            Ok(None) => return Ok(None),
            Err(e) if exceptions::is_subclass(e.class(), "java.io.IOException") => {
                return Err(PropertyFailure::wrap(path, e));
            }
            Err(e) => return Err(PropertyFailure::plain(e)),
        };
        let mut properties = Properties::new();
        let result = properties.load(&mut stream);
        // Java closes before entering the catch block. A close failure
        // during unwinding belongs to the original throwable.
        let close = stream.close().err().map(io_failure);
        match result {
            Ok(()) => match close {
                None => Ok(Some(properties)),
                Some(e) => Err(PropertyFailure::wrap(path, e)),
            },
            Err(LoadError::Io(e)) => {
                let mut failure = PropertyFailure::wrap(path, io_failure(e));
                failure.cause_suppressed.extend(close);
                Err(failure)
            }
            Err(LoadError::MalformedUnicode) => {
                let mut failure = PropertyFailure::plain(exception(
                    "java.lang.IllegalArgumentException",
                    "Malformed \\uxxxx encoding.",
                ));
                failure.suppressed.extend(close);
                Err(failure)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Resources;
    impl ResourceLoader for Resources {
        fn get_resource_as_stream<'a>(
            &'a self,
            path: &JStr,
        ) -> Result<Option<Box<dyn PropertyStream + 'a>>, ThrowableRef> {
            if path == "relative" {
                Ok(Some(Box::new(b"key:1\n".as_slice())))
            } else {
                Ok(None)
            }
        }
    }
    #[test]
    fn resource_names_are_verbatim() {
        let load = |name: &str| {
            PropertyUtils::loadPropertiesFile(
                Some(&name.into()),
                Some(ResourceClass::Loaded(&Resources)),
            )
            .unwrap()
        };
        assert!(load("/relative").is_none());
        assert_eq!(
            load("relative")
                .unwrap()
                .getProperty(&"key".into())
                .unwrap(),
            "1"
        );
    }
    #[test]
    fn validates_path_before_class() {
        assert_eq!(
            PropertyUtils::loadPropertiesFile(None, None)
                .unwrap_err()
                .thrown
                .class(),
            "java.lang.IllegalArgumentException"
        );
        assert_eq!(
            PropertyUtils::loadPropertiesFile(Some(&"a".into()), Some(ResourceClass::Bootstrap))
                .unwrap_err()
                .thrown
                .class(),
            "java.lang.NullPointerException"
        );
    }
}
