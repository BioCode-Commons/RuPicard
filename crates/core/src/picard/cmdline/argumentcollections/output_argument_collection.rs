//! Port of `picard/cmdline/argumentcollections/OutputArgumentCollection.java`
//! (owner: S0C).

use super::{
    empty_output_argument_collection as empty, required_output_argument_collection as required,
};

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
