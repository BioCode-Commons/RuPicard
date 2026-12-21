//! Port of `picard/sam/util/SAMComparisonArgumentCollection.java` (owner: T22).

#[allow(non_snake_case)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SAMComparisonArgumentCollection {
    pub LENIENT_HEADER: bool,
    pub LENIENT_DUP: bool,
    pub LENIENT_LOW_MQ_ALIGNMENT: bool,
    pub LENIENT_UNKNOWN_MQ_ALIGNMENT: bool,
    pub LOW_MQ_THRESHOLD: i32,
    pub COMPARE_MQ: bool,
}

impl Default for SAMComparisonArgumentCollection {
    fn default() -> Self {
        Self {
            LENIENT_HEADER: false,
            LENIENT_DUP: false,
            LENIENT_LOW_MQ_ALIGNMENT: false,
            LENIENT_UNKNOWN_MQ_ALIGNMENT: false,
            LOW_MQ_THRESHOLD: 3,
            COMPARE_MQ: false,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn defaults_are_independent() {
        let mut options = SAMComparisonArgumentCollection::default();
        assert_eq!(options.LOW_MQ_THRESHOLD, 3);
        options.LENIENT_DUP = true;
        assert_ne!(options, SAMComparisonArgumentCollection::default());
    }
}
