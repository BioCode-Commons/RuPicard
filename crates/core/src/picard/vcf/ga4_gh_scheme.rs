//! Port of `picard/vcf/GA4GHScheme.java` (owner: T26).

// Rows are indexed by CallState, columns by TruthState. Both arrays use
// enum declaration order, also used for OUTPUT_ALL_ROWS.
pub(super) const TRUTH: [&str; 11] = [
    "MISSING",
    "HOM_REF",
    "HET_REF_VAR1",
    "HET_VAR1_VAR2",
    "HOM_VAR1",
    "NO_CALL",
    "LOW_GQ",
    "LOW_DP",
    "VC_FILTERED",
    "GT_FILTERED",
    "IS_MIXED",
];
pub(super) const CALL: [&str; 17] = [
    "MISSING",
    "HOM_REF",
    "HET_REF_VAR1",
    "HET_VAR1_VAR2",
    "HOM_VAR1",
    "HET_REF_VAR2",
    "HET_REF_VAR3",
    "HET_VAR1_VAR3",
    "HET_VAR3_VAR4",
    "HOM_VAR2",
    "HOM_VAR3",
    "NO_CALL",
    "LOW_GQ",
    "LOW_DP",
    "VC_FILTERED",
    "GT_FILTERED",
    "IS_MIXED",
];
#[rustfmt::skip]
pub(super) const SCHEME:[[&str;11];17]=[
    ["NA", "TN", "TN,FN", "FN", "FN", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY"], // MISSING
    ["TN", "TN", "TN,FN", "FN", "FN", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY"], // HOM_REF
    ["FP,TN", "FP,TN", "TP,TN", "TP,FN", "TP,FN", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY"], // HET_REF_VAR1
    ["FP", "FP", "TP,FP", "TP", "TP,FP,FN", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY"], // HET_VAR1_VAR2
    ["FP", "FP", "TP,FP", "TP,FN", "TP", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY"], // HOM_VAR1
    ["NA", "NA", "FP,TN,FN", "NA", "FP,FN", "NA", "NA", "NA", "NA", "NA", "NA"], // HET_REF_VAR2
    ["NA", "NA", "NA", "FP,FN", "NA", "NA", "NA", "NA", "NA", "NA", "NA"], // HET_REF_VAR3
    ["NA", "NA", "NA", "TP,FP,FN", "NA", "NA", "NA", "NA", "NA", "NA", "NA"], // HET_VAR1_VAR3
    ["FP", "FP", "FP,FN", "FP,FN", "FP,FN", "NA", "NA", "NA", "NA", "NA", "NA"], // HET_VAR3_VAR4
    ["NA", "NA", "FP,FN", "TP,FN", "FP,FN", "NA", "NA", "NA", "NA", "NA", "NA"], // HOM_VAR2
    ["NA", "NA", "NA", "FP,FN", "NA", "NA", "NA", "NA", "NA", "NA", "NA"], // HOM_VAR3
    ["EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY"], // NO_CALL
    ["EMPTY", "TN", "TN,FN", "FN", "FN", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY"], // LOW_GQ
    ["EMPTY", "TN", "TN,FN", "FN", "FN", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY"], // LOW_DP
    ["EMPTY", "TN", "TN,FN", "FN", "FN", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY"], // VC_FILTERED
    ["EMPTY", "TN", "TN,FN", "FN", "FN", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY"], // GT_FILTERED
    ["EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY", "EMPTY"], // IS_MIXED
];
