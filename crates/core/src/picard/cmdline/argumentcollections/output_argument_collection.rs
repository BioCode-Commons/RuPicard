//! Port of `picard/cmdline/argumentcollections/OutputArgumentCollection.java`
//! (owner: S0C).

use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::arguments::{self, Handle, Target};

use super::{
    empty_output_argument_collection as empty, required_output_argument_collection as required,
};

/// `getOutputFile()` of one of the two stock collections, as `File.getPath()`.
pub fn output_file<T: Transport>(
    ch: &mut Channel<T>,
    collection: Handle,
    class: &JavaString,
) -> Result<Option<JavaString>, Fault> {
    if class.eq_str(empty::CLASS) {
        return Ok(None);
    }
    if !class.eq_str(required::CLASS) {
        return Err(Fault::Internal(format!(
            "the output argument collection {class} needs the port of its tool"
        )));
    }
    match arguments::field_get(ch, Target::Object(collection), required::CLASS, "OUTPUT")? {
        Value::Null => Ok(None),
        Value::File(p) => Ok(Some(p)),
        v => Err(Fault::Internal(format!("OUTPUT is {v:?}"))),
    }
}
