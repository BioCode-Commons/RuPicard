//! Command group from Picard 3.5.0.
use crate::picard::util::help::help_constants::HelpConstants;
pub struct OtherProgramGroup;
#[allow(non_snake_case)]
impl OtherProgramGroup {
    pub const fn getName() -> &'static str {
        HelpConstants::DOC_CAT_OTHER
    }
    pub const fn getDescription() -> &'static str {
        HelpConstants::DOC_CAT_OTHER_SUMMARY
    }
}
