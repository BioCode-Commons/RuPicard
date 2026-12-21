//! Options from picard.flow.FlowBasedArgumentCollection.
#[derive(Clone, Copy, Debug, Default)]
pub struct FlowBasedArgumentCollection {
    pub ignore_t0_tag: bool,
    pub filling_value: f64,
}
impl FlowBasedArgumentCollection {
    pub const FLOW_IGNORE_T0_TAG_LONG_NAME: &str = "flow-ignore-t0-tag";
    pub const FILLING_VALUE_LONG_NAME: &str = "flow-fill-empty-bins-value";
    pub fn new() -> Self {
        Self::default()
    }
}
