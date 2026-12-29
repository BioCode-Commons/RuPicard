//! Port of `picard/cmdline/argumentcollections/IntervalArgumentCollection.java`
//! (owner: S0C).
use rupicard_jdk::java::lang::j_str::JStr;

/// Implemented by the argument collections of the commands that take intervals.
#[allow(non_snake_case)]
pub trait IntervalArgumentCollection {
    /// The interval file given by the user, or the default, if any.
    fn getIntervalFile(&self) -> Option<&JStr>;
}
