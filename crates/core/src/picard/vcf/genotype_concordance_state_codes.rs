//! Port of `picard/vcf/GenotypeConcordanceStateCodes.java` (owner: T26).

#[allow(non_camel_case_types)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
#[repr(u8)]
pub enum GenotypeConcordanceStateCodes {
    MISSING_CODE,
    HOM_REF_CODE,
    HET_REF_VAR1_CODE,
    HET_VAR1_VAR2_CODE,
    HOM_VAR1_CODE,
    NO_CALL_CODE,
    LOW_GQ_CODE,
    LOW_DP_CODE,
    VC_FILTERED_CODE,
    GT_FILTERED_CODE,
    IS_MIXED_CODE,
    INCOMPARABLE_CODE,
}

impl GenotypeConcordanceStateCodes {
    pub const ALL: [Self; 12] = [
        Self::MISSING_CODE,
        Self::HOM_REF_CODE,
        Self::HET_REF_VAR1_CODE,
        Self::HET_VAR1_VAR2_CODE,
        Self::HOM_VAR1_CODE,
        Self::NO_CALL_CODE,
        Self::LOW_GQ_CODE,
        Self::LOW_DP_CODE,
        Self::VC_FILTERED_CODE,
        Self::GT_FILTERED_CODE,
        Self::IS_MIXED_CODE,
        Self::INCOMPARABLE_CODE,
    ];

    pub const fn ordinal(self) -> i32 {
        self as i32
    }

    pub const fn name(self) -> &'static str {
        match self {
            Self::MISSING_CODE => "MISSING_CODE",
            Self::HOM_REF_CODE => "HOM_REF_CODE",
            Self::HET_REF_VAR1_CODE => "HET_REF_VAR1_CODE",
            Self::HET_VAR1_VAR2_CODE => "HET_VAR1_VAR2_CODE",
            Self::HOM_VAR1_CODE => "HOM_VAR1_CODE",
            Self::NO_CALL_CODE => "NO_CALL_CODE",
            Self::LOW_GQ_CODE => "LOW_GQ_CODE",
            Self::LOW_DP_CODE => "LOW_DP_CODE",
            Self::VC_FILTERED_CODE => "VC_FILTERED_CODE",
            Self::GT_FILTERED_CODE => "GT_FILTERED_CODE",
            Self::IS_MIXED_CODE => "IS_MIXED_CODE",
            Self::INCOMPARABLE_CODE => "INCOMPARABLE_CODE",
        }
    }
}

impl std::fmt::Display for GenotypeConcordanceStateCodes {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}
