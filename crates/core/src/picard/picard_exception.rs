//! Port of `picard/PicardException.java` (owner: S0C), and how Rust raises a
//! Java exception at the stock position: the Throwable is constructed in Java
//! from its class (NEW_THROWABLE) and travels as a token, so that the JVM
//! prints and rethrows a real object.

use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::token::{Level, Token};
use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime;

/// The class.
pub const CLASS: &str = "picard.PicardException";

/// `new <class>(message[, cause])` in Java, as a fault to return where stock
/// throws. `cause` is a live token; its chain is appended to the new token's.
/// A message that has no Rust form (a lone surrogate) is an internal error.
pub fn throwable<T: Transport>(
    ch: &mut Channel<T>,
    class: &str,
    message: Option<&JavaString>,
    cause: Option<&Token>,
) -> Fault {
    let text = match message.map(JavaString::to_string_exact) {
        None => None,
        Some(Some(s)) => Some(s),
        Some(None) => {
            return Fault::Internal(format!(
                "cannot construct {class}: its message has a lone surrogate"
            ));
        }
    };
    let id = match runtime::new_throwable(ch, class, text.as_deref(), cause.map(|c| c.id)) {
        Ok(id) => id,
        Err(f) => return f,
    };
    let to_string = match message {
        None => JavaString::of(class),
        Some(m) => {
            let mut u = JavaString::of(class).0;
            u.extend(": ".encode_utf16());
            u.extend_from_slice(m.units());
            JavaString(u)
        }
    };
    let mut chain = vec![Level {
        class: JavaString::of(class),
        message: message.cloned(),
        to_string,
    }];
    if let Some(c) = cause {
        chain.extend(c.chain.iter().cloned());
    }
    Fault::Thrown(Token {
        id,
        context: None,
        chain,
    })
}

/// `new PicardException(message)`.
pub fn picard_exception<T: Transport>(ch: &mut Channel<T>, message: &JavaString) -> Fault {
    throwable(ch, CLASS, Some(message), None)
}

/// `new PicardException(message, cause)`.
pub fn picard_exception_from<T: Transport>(
    ch: &mut Channel<T>,
    message: &JavaString,
    cause: &Token,
) -> Fault {
    throwable(ch, CLASS, Some(message), Some(cause))
}
