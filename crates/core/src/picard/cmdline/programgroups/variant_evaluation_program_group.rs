//! Command group from Picard 3.5.0.
use crate::picard::util::help::help_constants::HelpConstants;
pub struct VariantEvaluationProgramGroup;
#[allow(non_snake_case)]
impl VariantEvaluationProgramGroup {
    pub const fn getName() -> &'static str {
        HelpConstants::DOC_CAT_VARIANT_EVALUATION
    }
    pub const fn getDescription() -> &'static str {
        HelpConstants::DOC_CAT_VARIANT_EVALUATION_SUMMARY
    }
}
