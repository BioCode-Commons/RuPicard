//! Port of `picard/nio/GATKUtils.java` (owner: S0C).
#![allow(non_snake_case)]

use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};

pub const NULL_OBJECT: &str = "Null object is not allowed here.";
pub struct GATKUtils;

impl GATKUtils {
    pub fn nonNull<T>(object: Option<T>) -> JResult<T> {
        match object {
            Some(value) => Ok(value),
            None => Self::nonNull_message(None, Some(NULL_OBJECT.into())),
        }
    }

    pub fn nonNull_message<T>(object: Option<T>, message: Option<JStr>) -> JResult<T> {
        object.ok_or(JavaException {
            class: "java.lang.IllegalArgumentException",
            message,
        })
    }

    /// As in the supplier overload, a present object bypasses even a null supplier.
    pub fn nonNull_supplier<T>(
        object: Option<T>,
        message: Option<&mut dyn FnMut() -> JResult<Option<JStr>>>,
    ) -> JResult<T> {
        if let Some(value) = object {
            return Ok(value);
        }
        let get = message.ok_or_else(|| JavaException {
            class: "java.lang.NullPointerException",
            message: Some(
                r#"Cannot invoke "java.util.function.Supplier.get()" because "message" is null"#
                    .into(),
            ),
        })?;
        Self::nonNull_message(None, get()?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::rc::Rc;
    #[test]
    fn bypasses_missing_supplier() {
        let x = Rc::new(3u8);
        let same = GATKUtils::nonNull_supplier(Some(x.clone()), None).unwrap();
        assert!(Rc::ptr_eq(&x, &same));
        assert_eq!(
            GATKUtils::nonNull_supplier::<()>(None, None)
                .unwrap_err()
                .class,
            "java.lang.NullPointerException"
        );
    }
    #[test]
    fn supplier_result_can_be_null_or_throw() {
        let mut calls = 0;
        let mut null = || {
            calls += 1;
            Ok(None)
        };
        assert!(GATKUtils::nonNull_supplier(Some(()), Some(&mut null)).is_ok());
        let error = GATKUtils::nonNull_supplier::<()>(None, Some(&mut null)).unwrap_err();
        assert_eq!(calls, 1);
        assert_eq!(error.class, "java.lang.IllegalArgumentException");
        assert!(error.message.is_none());
        let mut throws = || {
            Err(JavaException {
                class: "java.lang.ArithmeticException",
                message: None,
            })
        };
        assert_eq!(
            GATKUtils::nonNull_supplier::<()>(None, Some(&mut throws))
                .unwrap_err()
                .class,
            "java.lang.ArithmeticException"
        );
    }
    #[test]
    fn default_and_explicit_messages() {
        assert_eq!(
            GATKUtils::nonNull::<()>(None).unwrap_err().message.unwrap(),
            NULL_OBJECT
        );
        let msg = JStr::from_units(vec![0, 0xdff0, 0x80]);
        assert_eq!(
            GATKUtils::nonNull_message::<()>(None, Some(msg.clone()))
                .unwrap_err()
                .message,
            Some(msg)
        );
    }
}
