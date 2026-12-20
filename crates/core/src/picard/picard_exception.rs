//! Port of `picard/PicardException.java` (owner: S0C), and how Rust raises a
//! Java exception at the stock position: the Throwable is constructed in Java
//! from its class (NEW_THROWABLE) and travels as a token, so that the JVM
//! prints and rethrows a real object.

use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::token::Token;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime::{self, Arguments};

/// The class.
pub const CLASS: &str = "picard.PicardException";

/// `new <class>(message[, cause])` in Java, as a fault to return where stock
/// throws. `cause` is a live token. The texts of the new token are the object's
/// own.
pub fn throwable<T: Transport>(
    ch: &mut Channel<T>,
    class: &str,
    message: Option<&JavaString>,
    cause: Option<&Token>,
) -> Fault {
    raised(
        ch,
        class,
        match cause {
            None => Arguments::Message(message),
            Some(c) => Arguments::MessageAndCause(message, c.id),
        },
    )
}

/// `new <class>(cause)`: the constructor asks the cause for its `toString()`.
pub fn throwable_from<T: Transport>(ch: &mut Channel<T>, class: &str, cause: &Token) -> Fault {
    raised(ch, class, Arguments::Cause(cause.id))
}

fn raised<T: Transport>(ch: &mut Channel<T>, class: &str, arguments: Arguments<'_>) -> Fault {
    match runtime::new_throwable(ch, class, arguments) {
        Ok(t) => Fault::Thrown(t),
        Err(f) => f,
    }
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
