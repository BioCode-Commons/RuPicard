//! Command group from Picard 3.5.0.
use crate::picard::util::help::help_constants::HelpConstants;
pub struct BaseCallingProgramGroup;
#[allow(non_snake_case)]
impl BaseCallingProgramGroup {
    pub const fn getName() -> &'static str {
        HelpConstants::DOC_CAT_BASE_CALLING
    }
    pub const fn getDescription() -> &'static str {
        HelpConstants::DOC_CAT_BASE_CALLING_SUMMARY
    }
}
