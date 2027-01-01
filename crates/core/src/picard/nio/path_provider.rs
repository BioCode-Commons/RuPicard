//! Availability means that path configuration succeeded. No service is probed.
#![allow(non_snake_case)]
use super::google_storage_utils::GoogleStorageUtils;
use rupicard_boundary::wire::JavaString;
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::sync::LazyLock;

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
static GCS: LazyLock<PathProvider> = LazyLock::new(|| {
    // This registration only stores values and never constructs a cloud client.
    PathProvider::new(&mut Gcs(GoogleStorageUtils::initialize))
        .expect("local GCS settings registration is infallible")
});
impl PathProvider {
    pub fn new(initializer: &mut impl ProviderInitializer) -> JResult<Self> {
        Ok(Self {
            name: JavaString::of("GCS"),
            is_available: initializer.initialize()?,
        })
    }
    pub fn values() -> [&'static Self; 1] {
        [&GCS]
    }
    pub fn name(&self) -> &str {
        "GCS"
    }
    pub fn ordinal(&self) -> i32 {
        0
    }
    pub fn valueOf(name: Option<&JStr>) -> JResult<&'static Self> {
        let provider = &*GCS;
        let name = name.ok_or_else(|| JavaException {
            class: "java.lang.NullPointerException",
            message: Some(JStr::from("Name is null")),
        })?;
        if name.as_units() == provider.name.units() {
            return Ok(provider);
        }
        let mut message = JStr::from("No enum constant picard.nio.PathProvider.");
        message.push_jstr(name);
        Err(JavaException {
            class: "java.lang.IllegalArgumentException",
            message: Some(message),
        })
    }
}
pub fn values() -> [&'static PathProvider; 1] {
    PathProvider::values()
}

#[cfg(test)]
mod tests {
    use super::*;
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
    #[test]
    fn repeated_values_share_the_initialized_constant() {
        let gcs = values()[0];
        assert_eq!(gcs.name(), "GCS");
        assert_eq!(gcs.ordinal(), 0);
        assert!(gcs.is_available);
        assert!(std::ptr::eq(
            gcs,
            PathProvider::valueOf(Some(&JStr::from("GCS"))).unwrap()
        ));
        assert!(std::ptr::eq(gcs, PathProvider::values()[0]));
        assert_eq!(
            PathProvider::valueOf(None).unwrap_err().class,
            "java.lang.NullPointerException"
        );
    }
}
