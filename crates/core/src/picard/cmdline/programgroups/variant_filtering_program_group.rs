//! Command group from Picard 3.5.0.
use crate::picard::util::help::help_constants::HelpConstants;
pub struct VariantFilteringProgramGroup;
#[allow(non_snake_case)]
impl VariantFilteringProgramGroup {
    pub const fn getName() -> &'static str {
        HelpConstants::DOC_CAT_VARIANT_FILTERING
    }
    pub const fn getDescription() -> &'static str {
        HelpConstants::DOC_CAT_VARIANT_FILTERING_SUMMARY
    }
}
