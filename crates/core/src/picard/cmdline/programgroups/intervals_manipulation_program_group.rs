//! Command group from Picard 3.5.0.
use crate::picard::util::help::help_constants::HelpConstants;
pub struct IntervalsManipulationProgramGroup;
#[allow(non_snake_case)]
impl IntervalsManipulationProgramGroup {
    pub const fn getName() -> &'static str {
        HelpConstants::DOC_CAT_INTERVALS_MANIPULATION
    }
    pub const fn getDescription() -> &'static str {
        HelpConstants::DOC_CAT_INTERVALS_MANIPULATION_SUMMARY
    }
}
