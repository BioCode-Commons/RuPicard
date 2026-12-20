//! Command group from Picard 3.5.0.
use crate::picard::util::help::help_constants::HelpConstants;
pub struct ReadDataManipulationProgramGroup;
#[allow(non_snake_case)]
impl ReadDataManipulationProgramGroup {
    pub const fn getName() -> &'static str {
        HelpConstants::DOC_CAT_READ_DATA_MANIPULATION
    }
    pub const fn getDescription() -> &'static str {
        HelpConstants::DOC_CAT_READ_DATA_MANIPULATION_SUMMARY
    }
}
