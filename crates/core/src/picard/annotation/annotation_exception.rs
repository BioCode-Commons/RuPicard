//! Port of `picard/annotation/AnnotationException.java` (owner: T29).

use crate::picard::picard_exception::{PicardException, ThrowableRef};
use rupicard_jdk::java::lang::j_str::JStr;
use std::{ops::Deref, sync::Arc};

const CLASS: &str = "picard.annotation.AnnotationException";

#[derive(Clone, Debug)]
pub struct AnnotationException(PicardException);

impl AnnotationException {
    pub fn new(message: Option<Arc<JStr>>) -> Self {
        Self(PicardException(ThrowableRef::message(CLASS, message)))
    }
    pub fn with_cause(message: Option<Arc<JStr>>, cause: Option<ThrowableRef>) -> Self {
        Self(PicardException(ThrowableRef::with_cause(
            CLASS, message, cause,
        )))
    }
}
impl Deref for AnnotationException {
    type Target = PicardException;
    fn deref(&self) -> &PicardException {
        &self.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn annotation_preserves_the_parent_type_and_message_reference() {
        let text = Arc::new(JStr::from_units(vec![0, 0xd800, 0x61]));
        let error = AnnotationException::new(Some(text.clone()));
        let parent: &PicardException = &error;
        assert_eq!(parent.class(), CLASS);
        assert!(Arc::ptr_eq(&text, &parent.getMessage().unwrap()));
        assert!(error.toString().as_units().ends_with(text.as_units()));
    }
    #[test]
    fn cause_reference_remains_live_across_subclasses() {
        let parent = PicardException::new(None);
        let wrapper = AnnotationException::with_cause(None, Some(parent.as_throwable().clone()));
        let root = ThrowableRef::message("java.io.IOException", None);
        parent.initCause(Some(root.clone())).unwrap();
        assert!(
            wrapper
                .getCause()
                .unwrap()
                .getCause()
                .unwrap()
                .ptr_eq(&root)
        );
    }
}
