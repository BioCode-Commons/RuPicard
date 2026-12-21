//! Port of `picard/cmdline/argumentcollections/IntervalArgumentCollection.java`
//! (owner: S0C).

/// `getIntervalFile()`: the interval file (its path), if any. The collections
/// that implement it belong to their tools.
#[allow(non_snake_case)]
pub trait IntervalArgumentCollection {
    /// The interval file given by the user, or the default, if any.
    fn getIntervalFile(&self) -> Option<&rupicard_boundary::wire::JavaString>;

    fn interval_file(&self) -> Option<&rupicard_boundary::wire::JavaString> {
        self.getIntervalFile()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rupicard_boundary::wire::JavaString;
    struct Intervals(Option<JavaString>);
    impl IntervalArgumentCollection for Intervals {
        fn getIntervalFile(&self) -> Option<&JavaString> {
            self.0.as_ref()
        }
    }
    #[test]
    fn interval_file_retains_null_and_utf16_units() {
        let mut intervals = Intervals(None);
        assert!(intervals.getIntervalFile().is_none());
        intervals.0 = Some(JavaString(vec![65, 0xd800, 66]));
        assert_eq!(intervals.interval_file().unwrap().units(), [65, 0xd800, 66]);
    }
}
