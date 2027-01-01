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

/// The class.
pub const CLASS: &str = "picard.PicardException";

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
