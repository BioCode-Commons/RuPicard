//! Port of `picard/cmdline/argumentcollections/EmptyOutputArgumentCollection.java`
//! (owner: S0C). It has no output file: see
//! [`super::output_argument_collection::output_file`].

/// The class.
pub const CLASS: &str = "picard.cmdline.argumentcollections.EmptyOutputArgumentCollection";

#[derive(Default)]
pub struct EmptyOutputArgumentCollection;
#[allow(non_snake_case)]
impl EmptyOutputArgumentCollection {
    pub fn getOutputFile(&self) -> Option<&str> {
        None
    }
}
