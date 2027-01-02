//! Availability means that path configuration succeeded. No service is probed.
#![allow(non_snake_case)]
use rupicard_boundary::wire::JavaString;
use rupicard_jdk::java::lang::throwable::JResult;

pub trait ProviderInitializer {
    fn initialize(&mut self) -> JResult<bool>;
}

/// The GCS constant's override only absorbs NoClassDefFoundError.
pub struct Gcs<F>(pub F);
impl<F: FnMut() -> JResult<()>> ProviderInitializer for Gcs<F> {
    fn initialize(&mut self) -> JResult<bool> {
        match (self.0)() {
            Ok(()) => Ok(true),
            Err(e) if e.class == "java.lang.NoClassDefFoundError" => Ok(false),
            Err(e) => Err(e),
        }
    }
}

#[derive(Debug, PartialEq, Eq)]
pub struct PathProvider {
    pub name: JavaString,
    pub is_available: bool,
}
impl PathProvider {
    pub fn new(initializer: &mut impl ProviderInitializer) -> JResult<Self> {
        Ok(Self {
            name: JavaString::of("GCS"),
            is_available: initializer.initialize()?,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rupicard_jdk::java::lang::throwable::JavaException;
    #[test]
    fn missing_class_is_the_only_swallowed_failure() {
        for class in [
            "java.lang.NoClassDefFoundError",
            "java.lang.LinkageError",
            "java.lang.ExceptionInInitializerError",
            "java.lang.RuntimeException",
        ] {
            let err = JavaException {
                class,
                message: None,
            };
            let result = PathProvider::new(&mut Gcs(|| Err(err.clone())));
            if class == "java.lang.NoClassDefFoundError" {
                assert!(!result.unwrap().is_available);
            } else {
                assert_eq!(result.unwrap_err(), err);
            }
        }
    }
}
