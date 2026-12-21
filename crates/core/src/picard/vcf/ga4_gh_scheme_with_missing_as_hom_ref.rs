//! Port of `picard/vcf/GA4GHSchemeWithMissingAsHomRef.java` (owner: T26).

use super::{
    genotype_concordance_scheme::{
        EMPTY, FN_ONLY, FP_FN, FP_ONLY, FP_TN, FP_TN_FN, GenotypeConcordanceScheme, NA, Row,
        SchemeDefinition, TN_FN, TN_ONLY, TP_FN, TP_FP, TP_FP_FN, TP_ONLY, TP_TN,
    },
    genotype_concordance_states::CallState,
};
use crate::picard::cmdline::command_line_program::NativeResult;

pub struct GA4GHSchemeWithMissingAsHomRef;

#[allow(non_snake_case)]
impl SchemeDefinition for GA4GHSchemeWithMissingAsHomRef {
    fn initiateScheme(&self, scheme: &mut GenotypeConcordanceScheme) -> NativeResult<()> {
        // Columns follow TruthState::ALL. Rows keep the order of Picard's addRow calls.
        #[rustfmt::skip]
        const ROWS: [(CallState, Row); CallState::ALL.len()] = [
            (CallState::MISSING,       [TN_ONLY, TN_ONLY, TN_FN,    FN_ONLY,  FN_ONLY,  EMPTY, EMPTY, EMPTY, EMPTY, EMPTY, EMPTY]),
            (CallState::HOM_REF,       [TN_ONLY, TN_ONLY, TN_FN,    FN_ONLY,  FN_ONLY,  EMPTY, EMPTY, EMPTY, EMPTY, EMPTY, EMPTY]),
            (CallState::HET_REF_VAR1,  [FP_TN,   FP_TN,   TP_TN,    TP_FN,    TP_FN,    EMPTY, EMPTY, EMPTY, EMPTY, EMPTY, EMPTY]),
            (CallState::HET_REF_VAR2,  [NA,      NA,      FP_TN_FN, NA,       FP_FN,    NA,    NA,    NA,    NA,    NA,    NA]),
            (CallState::HET_REF_VAR3,  [NA,      NA,      NA,       FP_FN,    NA,       NA,    NA,    NA,    NA,    NA,    NA]),
            (CallState::HET_VAR1_VAR2, [FP_ONLY, FP_ONLY, TP_FP,    TP_ONLY,  TP_FP_FN, EMPTY, EMPTY, EMPTY, EMPTY, EMPTY, EMPTY]),
            (CallState::HET_VAR1_VAR3, [NA,      NA,      NA,       TP_FP_FN, NA,       NA,    NA,    NA,    NA,    NA,    NA]),
            (CallState::HET_VAR3_VAR4, [FP_ONLY, FP_ONLY, FP_FN,    FP_FN,    FP_FN,    NA,    NA,    NA,    NA,    NA,    NA]),
            (CallState::HOM_VAR1,      [FP_ONLY, FP_ONLY, TP_FP,    TP_FN,    TP_ONLY,  EMPTY, EMPTY, EMPTY, EMPTY, EMPTY, EMPTY]),
            (CallState::HOM_VAR2,      [NA,      NA,      FP_FN,    TP_FN,    FP_FN,    NA,    NA,    NA,    NA,    NA,    NA]),
            (CallState::HOM_VAR3,      [NA,      NA,      NA,       FP_FN,    NA,       NA,    NA,    NA,    NA,    NA,    NA]),
            (CallState::NO_CALL,       [EMPTY,   EMPTY,   EMPTY,    EMPTY,    EMPTY,    EMPTY, EMPTY, EMPTY, EMPTY, EMPTY, EMPTY]),
            (CallState::VC_FILTERED,   [TN_ONLY, TN_ONLY, TN_FN,    FN_ONLY,  FN_ONLY,  EMPTY, EMPTY, EMPTY, EMPTY, EMPTY, EMPTY]),
            (CallState::GT_FILTERED,   [TN_ONLY, TN_ONLY, TN_FN,    FN_ONLY,  FN_ONLY,  EMPTY, EMPTY, EMPTY, EMPTY, EMPTY, EMPTY]),
            (CallState::LOW_GQ,        [TN_ONLY, TN_ONLY, TN_FN,    FN_ONLY,  FN_ONLY,  EMPTY, EMPTY, EMPTY, EMPTY, EMPTY, EMPTY]),
            (CallState::LOW_DP,        [TN_ONLY, TN_ONLY, TN_FN,    FN_ONLY,  FN_ONLY,  EMPTY, EMPTY, EMPTY, EMPTY, EMPTY, EMPTY]),
            (CallState::IS_MIXED,      [EMPTY,   EMPTY,   EMPTY,    EMPTY,    EMPTY,    EMPTY, EMPTY, EMPTY, EMPTY, EMPTY, EMPTY]),
        ];
        for (call, entries) in &ROWS {
            scheme.addRow(*call, entries)?;
        }
        Ok(())
    }
}
