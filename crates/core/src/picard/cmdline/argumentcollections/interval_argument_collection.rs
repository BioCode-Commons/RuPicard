//! Port of `picard/cmdline/argumentcollections/IntervalArgumentCollection.java`
//! (owner: S0C).

/// `getIntervalFile()`: the interval file (its path), if any. The collections
/// that implement it belong to their tools.
pub trait IntervalArgumentCollection {
    /// The interval file given by the user, or the default, if any.
    fn interval_file(&self) -> Option<&rupicard_boundary::wire::JavaString>;
}
