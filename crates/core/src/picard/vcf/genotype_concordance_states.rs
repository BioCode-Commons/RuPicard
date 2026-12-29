//! Port of `picard/vcf/GenotypeConcordanceStates.java` (owner: T26).

use super::genotype_concordance_state_codes::GenotypeConcordanceStateCodes as Code;
use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::NativeResult;
use rupicard_jdk::java::lang::throwable::JavaException;
use std::{any::Any, collections::HashMap, sync::LazyLock};

pub static TRUTH_MAP: LazyLock<HashMap<i32, TruthState>> = LazyLock::new(TruthState::getCodeMap);
pub static CALL_MAP: LazyLock<HashMap<i32, CallState>> = LazyLock::new(CallState::getCodeMap);

fn illegal_state() -> JavaException {
    exceptions::error("java.lang.IllegalStateException", "Shouldn't be here.")
}

#[allow(non_camel_case_types)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
#[repr(u8)]
pub enum TruthState {
    MISSING,
    HOM_REF,
    HET_REF_VAR1,
    HET_VAR1_VAR2,
    HOM_VAR1,
    NO_CALL,
    LOW_GQ,
    LOW_DP,
    VC_FILTERED,
    GT_FILTERED,
    IS_MIXED,
}

impl TruthState {
    pub const ALL: [Self; 11] = [
        Self::MISSING,
        Self::HOM_REF,
        Self::HET_REF_VAR1,
        Self::HET_VAR1_VAR2,
        Self::HOM_VAR1,
        Self::NO_CALL,
        Self::LOW_GQ,
        Self::LOW_DP,
        Self::VC_FILTERED,
        Self::GT_FILTERED,
        Self::IS_MIXED,
    ];

    pub const fn ordinal(self) -> i32 {
        self as i32
    }

    pub const fn name(self) -> &'static str {
        match self {
            Self::MISSING => "MISSING",
            Self::HOM_REF => "HOM_REF",
            Self::HET_REF_VAR1 => "HET_REF_VAR1",
            Self::HET_VAR1_VAR2 => "HET_VAR1_VAR2",
            Self::HOM_VAR1 => "HOM_VAR1",
            Self::NO_CALL => "NO_CALL",
            Self::LOW_GQ => "LOW_GQ",
            Self::LOW_DP => "LOW_DP",
            Self::VC_FILTERED => "VC_FILTERED",
            Self::GT_FILTERED => "GT_FILTERED",
            Self::IS_MIXED => "IS_MIXED",
        }
    }
}

impl std::fmt::Display for TruthState {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}

#[allow(non_snake_case)]
impl TruthState {
    // The enum discriminant is the Java ordinal. The comparison code is
    // stored separately because several call states share the same code.
    const CODES: [i32; Self::ALL.len()] = [
        Self::initCode(Code::MISSING_CODE),
        Self::initCode(Code::HOM_REF_CODE),
        Self::initCode(Code::HET_REF_VAR1_CODE),
        Self::initCode(Code::HET_VAR1_VAR2_CODE),
        Self::initCode(Code::HOM_VAR1_CODE),
        Self::initCode(Code::NO_CALL_CODE),
        Self::initCode(Code::LOW_GQ_CODE),
        Self::initCode(Code::LOW_DP_CODE),
        Self::initCode(Code::VC_FILTERED_CODE),
        Self::initCode(Code::GT_FILTERED_CODE),
        Self::initCode(Code::IS_MIXED_CODE),
    ];

    const fn initCode(code: Code) -> i32 {
        code.ordinal()
    }

    pub const fn getCode(self) -> i32 {
        Self::CODES[self as usize]
    }

    pub fn getCodeMap() -> HashMap<i32, Self> {
        let mut map = HashMap::with_capacity(Self::ALL.len());
        for state in Self::ALL {
            map.insert(state.getCode(), state);
        }
        map
    }

    pub fn getHom(allele_idx: i32) -> NativeResult<Self> {
        match allele_idx {
            0 => Ok(Self::HOM_REF),
            1 => Ok(Self::HOM_VAR1),
            _ => Err(illegal_state().into()),
        }
    }

    pub fn getVar(allele0idx: i32, allele1idx: i32) -> NativeResult<Self> {
        match (allele0idx, allele1idx) {
            (0, 1) | (1, 0) => Ok(Self::HET_REF_VAR1),
            (1, 2) | (2, 1) => Ok(Self::HET_VAR1_VAR2),
            _ => Err(illegal_state().into()),
        }
    }
}

#[allow(non_camel_case_types)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
#[repr(u8)]
pub enum CallState {
    MISSING,
    HOM_REF,
    HET_REF_VAR1,
    HET_VAR1_VAR2,
    HOM_VAR1,
    HET_REF_VAR2,
    HET_REF_VAR3,
    HET_VAR1_VAR3,
    HET_VAR3_VAR4,
    HOM_VAR2,
    HOM_VAR3,
    NO_CALL,
    LOW_GQ,
    LOW_DP,
    VC_FILTERED,
    GT_FILTERED,
    IS_MIXED,
}

impl CallState {
    pub const ALL: [Self; 17] = [
        Self::MISSING,
        Self::HOM_REF,
        Self::HET_REF_VAR1,
        Self::HET_VAR1_VAR2,
        Self::HOM_VAR1,
        Self::HET_REF_VAR2,
        Self::HET_REF_VAR3,
        Self::HET_VAR1_VAR3,
        Self::HET_VAR3_VAR4,
        Self::HOM_VAR2,
        Self::HOM_VAR3,
        Self::NO_CALL,
        Self::LOW_GQ,
        Self::LOW_DP,
        Self::VC_FILTERED,
        Self::GT_FILTERED,
        Self::IS_MIXED,
    ];

    pub const fn ordinal(self) -> i32 {
        self as i32
    }

    pub const fn name(self) -> &'static str {
        match self {
            Self::MISSING => "MISSING",
            Self::HOM_REF => "HOM_REF",
            Self::HET_REF_VAR1 => "HET_REF_VAR1",
            Self::HET_VAR1_VAR2 => "HET_VAR1_VAR2",
            Self::HOM_VAR1 => "HOM_VAR1",
            Self::HET_REF_VAR2 => "HET_REF_VAR2",
            Self::HET_REF_VAR3 => "HET_REF_VAR3",
            Self::HET_VAR1_VAR3 => "HET_VAR1_VAR3",
            Self::HET_VAR3_VAR4 => "HET_VAR3_VAR4",
            Self::HOM_VAR2 => "HOM_VAR2",
            Self::HOM_VAR3 => "HOM_VAR3",
            Self::NO_CALL => "NO_CALL",
            Self::LOW_GQ => "LOW_GQ",
            Self::LOW_DP => "LOW_DP",
            Self::VC_FILTERED => "VC_FILTERED",
            Self::GT_FILTERED => "GT_FILTERED",
            Self::IS_MIXED => "IS_MIXED",
        }
    }
}

impl std::fmt::Display for CallState {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}

#[allow(non_snake_case)]
impl CallState {
    // The enum discriminant is the Java ordinal. The comparison code is
    // stored separately because several call states share the same code.
    const CODES: [i32; Self::ALL.len()] = [
        Self::initCode(Code::MISSING_CODE),
        Self::initCode(Code::HOM_REF_CODE),
        Self::initCode(Code::HET_REF_VAR1_CODE),
        Self::initCode(Code::HET_VAR1_VAR2_CODE),
        Self::initCode(Code::HOM_VAR1_CODE),
        Self::initCode(Code::INCOMPARABLE_CODE),
        Self::initCode(Code::INCOMPARABLE_CODE),
        Self::initCode(Code::INCOMPARABLE_CODE),
        Self::initCode(Code::INCOMPARABLE_CODE),
        Self::initCode(Code::INCOMPARABLE_CODE),
        Self::initCode(Code::INCOMPARABLE_CODE),
        Self::initCode(Code::NO_CALL_CODE),
        Self::initCode(Code::LOW_GQ_CODE),
        Self::initCode(Code::LOW_DP_CODE),
        Self::initCode(Code::VC_FILTERED_CODE),
        Self::initCode(Code::GT_FILTERED_CODE),
        Self::initCode(Code::IS_MIXED_CODE),
    ];

    const fn initCode(code: Code) -> i32 {
        code.ordinal()
    }

    pub const fn getCode(self) -> i32 {
        Self::CODES[self as usize]
    }

    pub fn getCodeMap() -> HashMap<i32, Self> {
        let mut map = HashMap::with_capacity(Self::ALL.len());
        for state in Self::ALL {
            map.insert(state.getCode(), state);
        }
        map
    }

    pub fn getHom(allele_idx: i32) -> NativeResult<Self> {
        match allele_idx {
            0 => Ok(Self::HOM_REF),
            1 => Ok(Self::HOM_VAR1),
            2 => Ok(Self::HOM_VAR2),
            3 => Ok(Self::HOM_VAR3),
            _ => Err(illegal_state().into()),
        }
    }

    pub fn getHet(allele0idx: i32, allele1idx: i32) -> NativeResult<Self> {
        let pair = (allele0idx.min(allele1idx), allele0idx.max(allele1idx));
        match pair {
            (0, 1) => Ok(Self::HET_REF_VAR1),
            (0, 2) => Ok(Self::HET_REF_VAR2),
            (0, 3) => Ok(Self::HET_REF_VAR3),
            (1, 2) => Ok(Self::HET_VAR1_VAR2),
            (1, 3) => Ok(Self::HET_VAR1_VAR3),
            // Picard represents both pairs with the same symbolic call.
            (2, 3) | (3, 4) => Ok(Self::HET_VAR3_VAR4),
            _ => Err(illegal_state().into()),
        }
    }
}

#[allow(non_camel_case_types)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
#[repr(u8)]
pub enum ContingencyState {
    TP,
    FP,
    TN,
    FN,
    NA,
    EMPTY,
}

impl ContingencyState {
    pub const ALL: [Self; 6] = [
        Self::TP,
        Self::FP,
        Self::TN,
        Self::FN,
        Self::NA,
        Self::EMPTY,
    ];

    pub const fn ordinal(self) -> i32 {
        self as i32
    }

    pub const fn name(self) -> &'static str {
        match self {
            Self::TP => "TP",
            Self::FP => "FP",
            Self::TN => "TN",
            Self::FN => "FN",
            Self::NA => "NA",
            Self::EMPTY => "EMPTY",
        }
    }
}

impl std::fmt::Display for ContingencyState {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}

#[derive(Copy, Clone, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub struct TruthAndCallStates {
    pub truth_state: TruthState,
    pub call_state: CallState,
}

#[allow(non_snake_case)]
impl TruthAndCallStates {
    pub const fn new(truth_state: TruthState, call_state: CallState) -> Self {
        Self {
            truth_state,
            call_state,
        }
    }

    pub fn equals(&self, other: Option<&dyn Any>) -> bool {
        other
            .and_then(|value| value.downcast_ref::<Self>())
            .is_some_and(|pair| self.compareTo(pair) == 0)
    }

    pub fn hashCode(&self) -> i32 {
        // Java enum identity hashes are VM-specific. Use native ordinal
        // values as inputs to the same pair hash calculation.
        self.truth_state
            .ordinal()
            .wrapping_mul(31)
            .wrapping_add(self.call_state.ordinal())
    }

    pub fn compareTo(&self, other: &Self) -> i32 {
        let result = self.truth_state.ordinal() - other.truth_state.ordinal();
        if result == 0 {
            self.call_state.ordinal() - other.call_state.ordinal()
        } else {
            result
        }
    }
}
