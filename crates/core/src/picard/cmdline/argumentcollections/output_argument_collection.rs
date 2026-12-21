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

#[allow(non_snake_case)]
pub trait OutputArgumentCollection {
    fn getOutputFile(&self) -> Option<&str>;
}

impl OutputArgumentCollection for empty::EmptyOutputArgumentCollection {
    fn getOutputFile(&self) -> Option<&str> {
        self.getOutputFile()
    }
}

impl OutputArgumentCollection for required::RequiredOutputArgumentCollection<'_> {
    fn getOutputFile(&self) -> Option<&str> {
        self.getOutputFile()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stock_getters_via_the_interface() {
        let mut target = required::RequiredOutputArgumentCollection::withOutput("result.txt");
        let empty = empty::EmptyOutputArgumentCollection;
        let getter = |out: &dyn OutputArgumentCollection| out.getOutputFile().map(str::to_owned);
        assert_eq!(getter(&target).as_deref(), Some("result.txt"));
        assert!(getter(&empty).is_none());
        target.output = None;
        assert!(getter(&target).is_none());
    }
}
