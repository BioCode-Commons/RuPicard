//! Command group from Picard 3.5.0.
use crate::picard::util::help::help_constants::HelpConstants;
pub struct DiagnosticsAndQCProgramGroup;
#[allow(non_snake_case)]
impl DiagnosticsAndQCProgramGroup {
    pub const fn getName() -> &'static str {
        HelpConstants::DOC_CAT_DIAGNOSTICS_AND_QC
    }
    pub const fn getDescription() -> &'static str {
        HelpConstants::DOC_CAT_DIAGNOSTICS_AND_QC_SUMMARY
    }
}
