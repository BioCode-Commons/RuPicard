//! Port of `picard/vcf/GenotypeConcordanceScheme.java` (owner: T26).

use super::genotype_concordance_states::{
    CallState, ContingencyState, TruthAndCallStates, TruthState,
};
use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::NativeResult;
use std::{cell::Cell, collections::HashSet};

pub(super) type Row = [&'static [ContingencyState]; TruthState::ALL.len()];

pub(super) const NA: &[ContingencyState] = &[ContingencyState::NA];
pub(super) const EMPTY: &[ContingencyState] = &[ContingencyState::EMPTY];
pub(super) const TP_ONLY: &[ContingencyState] = &[ContingencyState::TP];
pub(super) const FP_ONLY: &[ContingencyState] = &[ContingencyState::FP];
pub(super) const TN_ONLY: &[ContingencyState] = &[ContingencyState::TN];
pub(super) const FN_ONLY: &[ContingencyState] = &[ContingencyState::FN];
pub(super) const TP_FN: &[ContingencyState] = &[ContingencyState::TP, ContingencyState::FN];
pub(super) const TP_FP: &[ContingencyState] = &[ContingencyState::TP, ContingencyState::FP];
pub(super) const TP_TN: &[ContingencyState] = &[ContingencyState::TP, ContingencyState::TN];
pub(super) const FP_FN: &[ContingencyState] = &[ContingencyState::FP, ContingencyState::FN];
pub(super) const FP_TN: &[ContingencyState] = &[ContingencyState::FP, ContingencyState::TN];
pub(super) const FP_TN_FN: &[ContingencyState] = &[
    ContingencyState::FP,
    ContingencyState::TN,
    ContingencyState::FN,
];
pub(super) const TP_FP_FN: &[ContingencyState] = &[
    ContingencyState::TP,
    ContingencyState::FP,
    ContingencyState::FN,
];
pub(super) const TN_FN: &[ContingencyState] = &[ContingencyState::TN, ContingencyState::FN];

#[allow(non_snake_case)]
pub trait SchemeDefinition {
    fn initiateScheme(&self, scheme: &mut GenotypeConcordanceScheme) -> NativeResult<()>;
}

#[derive(Clone, Debug)]
pub struct GenotypeConcordanceScheme {
    // A row is installed atomically after checking the number of columns.
    rows: [Option<Row>; CallState::ALL.len()],
    is_validated: Cell<bool>,
}

#[allow(non_snake_case)]
impl GenotypeConcordanceScheme {
    pub const NA: &'static [ContingencyState] = NA;

    pub fn new(definition: impl SchemeDefinition) -> NativeResult<Self> {
        let mut scheme = Self {
            rows: [None; CallState::ALL.len()],
            is_validated: Cell::new(false),
        };
        definition.initiateScheme(&mut scheme)?;
        Ok(scheme)
    }

    pub fn addRow(
        &mut self,
        call_state: CallState,
        entries: &[&'static [ContingencyState]],
    ) -> NativeResult<()> {
        let row: Row = entries.try_into().map_err(|_| {
            exceptions::error(
                "picard.PicardException",
                "Length mismatch between concordanceStateArrays and TruthState.values()",
            )
        })?;
        self.rows[call_state as usize] = Some(row);
        Ok(())
    }

    pub fn getConcordanceStateArray(
        &self,
        truth_state: TruthState,
        call_state: CallState,
    ) -> Option<&[ContingencyState]> {
        self.getConcordanceStateArrayFor(TruthAndCallStates::new(truth_state, call_state))
    }

    pub fn getConcordanceStateArrayFor(
        &self,
        pair: TruthAndCallStates,
    ) -> Option<&[ContingencyState]> {
        self.rows[pair.call_state as usize]
            .as_ref()
            .map(|row| row[pair.truth_state as usize])
    }

    pub fn getContingencyStateString(
        &self,
        truth_state: TruthState,
        call_state: CallState,
    ) -> NativeResult<String> {
        let states = self
            .getConcordanceStateArray(truth_state, call_state)
            .ok_or("java.lang.NullPointerException")?;
        if states.is_empty() {
            return Ok("EMPTY".into());
        }
        Ok(states
            .iter()
            .map(|state| state.name())
            .collect::<Vec<_>>()
            .join(","))
    }

    pub fn getContingencyStateSet(&self, states: &[ContingencyState]) -> HashSet<ContingencyState> {
        states.iter().copied().collect()
    }

    pub fn validateScheme(&self) -> NativeResult<()> {
        if !self.is_validated.get() {
            for truth in TruthState::ALL {
                for call in CallState::ALL {
                    if self.rows[call as usize]
                        .as_ref()
                        .and_then(|row| row.get(truth as usize))
                        .is_none()
                    {
                        return Err(exceptions::error(
                            "picard.PicardException",
                            format!("Missing scheme tuple: [{truth}, {call}]"),
                        )
                        .into());
                    }
                }
            }
            self.is_validated.set(true);
        }
        Ok(())
    }
}
