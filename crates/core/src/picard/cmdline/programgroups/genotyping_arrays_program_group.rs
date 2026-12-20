//! Command group from Picard 3.5.0.
use crate::picard::util::help::help_constants::HelpConstants;
pub struct GenotypingArraysProgramGroup;
#[allow(non_snake_case)]
impl GenotypingArraysProgramGroup {
    pub const fn getName() -> &'static str {
        HelpConstants::DOC_CAT_GENOTYPING_ARRAYS_MANIPULATION
    }
    pub const fn getDescription() -> &'static str {
        HelpConstants::DOC_CAT_GENOTYPING_ARRAYS_MANIPULATION_SUMMARY
    }
}
