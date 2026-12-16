//! Port of `picard/nio/GATKUtils.java` (owner: S0C).

use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::wire::JavaString;

use crate::picard::picard_exception::throwable;

/// `nonNull(object)`'s message.
pub const NULL_OBJECT: &str = "Null object is not allowed here.";

/// `nonNull(object, message)`: the object, or an IllegalArgumentException.
pub fn non_null<T: Transport, V>(
    ch: &mut Channel<T>,
    object: Option<V>,
    message: &str,
) -> Result<V, Fault> {
    match object {
        Some(v) => Ok(v),
        None => Err(throwable(
            ch,
            "java.lang.IllegalArgumentException",
            Some(&JavaString::of(message)),
            None,
        )),
    }
}
