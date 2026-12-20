//! Command group from Picard 3.5.0.
use crate::picard::util::help::help_constants::HelpConstants;
pub struct ReferenceProgramGroup;
#[allow(non_snake_case)]
impl ReferenceProgramGroup {
    pub const fn getName() -> &'static str {
        HelpConstants::DOC_CAT_REFERENCE
    }
    pub const fn getDescription() -> &'static str {
        HelpConstants::DOC_CAT_REFERENCE_SUMMARY
    }
}
