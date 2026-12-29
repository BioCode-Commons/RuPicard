//! Options from picard.flow.FlowBasedArgumentCollection.
#[derive(Clone, Copy, Debug, Default)]
pub struct FlowBasedArgumentCollection {
    pub ignore_t0_tag: bool,
    pub filling_value: f64,
}
impl FlowBasedArgumentCollection {
    pub fn new() -> Self {
        Self::default()
    }
}
