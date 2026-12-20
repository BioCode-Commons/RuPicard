//! Command group from Picard 3.5.0.
use crate::picard::util::help::help_constants::HelpConstants;
pub struct VariantManipulationProgramGroup;
#[allow(non_snake_case)]
impl VariantManipulationProgramGroup {
    pub const fn getName() -> &'static str {
        HelpConstants::DOC_CAT_VARIANT_MANIPULATION
    }
    pub const fn getDescription() -> &'static str {
        HelpConstants::DOC_CAT_VARIANT_MANIPULATION_SUMMARY
    }
}
