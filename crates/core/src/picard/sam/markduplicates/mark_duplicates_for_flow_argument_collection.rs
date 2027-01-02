//! Port of `picard/sam/markduplicates/MarkDuplicatesForFlowArgumentCollection.java` (owner: T15).

#[allow(non_camel_case_types)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum FLOW_DUPLICATE_SELECTION_STRATEGY {
    FLOW_QUALITY_SUM_STRATEGY,
    FLOW_END_QUALITY_STRATEGY,
}

#[allow(non_snake_case)]
impl FLOW_DUPLICATE_SELECTION_STRATEGY {
    pub const fn values() -> [Self; 2] {
        [
            Self::FLOW_QUALITY_SUM_STRATEGY,
            Self::FLOW_END_QUALITY_STRATEGY,
        ]
    }

    pub const fn name(self) -> &'static str {
        match self {
            Self::FLOW_QUALITY_SUM_STRATEGY => "FLOW_QUALITY_SUM_STRATEGY",
            Self::FLOW_END_QUALITY_STRATEGY => "FLOW_END_QUALITY_STRATEGY",
        }
    }
}

impl std::fmt::Display for FLOW_DUPLICATE_SELECTION_STRATEGY {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}

#[allow(non_snake_case)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MarkDuplicatesForFlowArgumentCollection {
    pub FLOW_MODE: bool,
    pub FLOW_DUP_STRATEGY: Option<FLOW_DUPLICATE_SELECTION_STRATEGY>,
    pub FLOW_USE_END_IN_UNPAIRED_READS: bool,
    pub FLOW_USE_UNPAIRED_CLIPPED_END: bool,
    pub FLOW_UNPAIRED_END_UNCERTAINTY: i32,
    pub FLOW_UNPAIRED_START_UNCERTAINTY: i32,
    pub FLOW_SKIP_FIRST_N_FLOWS: i32,
    pub FLOW_Q_IS_KNOWN_END: bool,
    pub FLOW_EFFECTIVE_QUALITY_THRESHOLD: i32,
}

impl Default for MarkDuplicatesForFlowArgumentCollection {
    fn default() -> Self {
        Self {
            FLOW_MODE: false,
            FLOW_DUP_STRATEGY: Some(FLOW_DUPLICATE_SELECTION_STRATEGY::FLOW_QUALITY_SUM_STRATEGY),
            FLOW_USE_END_IN_UNPAIRED_READS: false,
            FLOW_USE_UNPAIRED_CLIPPED_END: false,
            FLOW_UNPAIRED_END_UNCERTAINTY: 0,
            FLOW_UNPAIRED_START_UNCERTAINTY: 0,
            FLOW_SKIP_FIRST_N_FLOWS: 0,
            FLOW_Q_IS_KNOWN_END: false,
            FLOW_EFFECTIVE_QUALITY_THRESHOLD: 15,
        }
    }
}
