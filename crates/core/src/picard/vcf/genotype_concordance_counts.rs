//! Port of `picard/vcf/GenotypeConcordanceCounts.java` (owner: T26).

use super::genotype_concordance_scheme::GenotypeConcordanceScheme;
use super::genotype_concordance_states::{
    CallState, ContingencyState, TruthAndCallStates, TruthState,
};
use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::NativeResult;
use std::collections::{BTreeMap, HashSet};

#[derive(Debug, Clone, Default)]
pub struct GenotypeConcordanceCounts {
    // Histogram<TruthAndCallStates> stores double-valued bins, ordered by
    // truth ordinal then call ordinal. The two finite domains fit a dense table.
    counter: [[f64; CallState::ALL.len()]; TruthState::ALL.len()],
}

#[allow(non_snake_case)]
impl GenotypeConcordanceCounts {
    pub const HOM_REF_TRUTH_STATES: &'static [TruthState] = &[TruthState::HOM_REF];
    pub const HET_TRUTH_STATES: &'static [TruthState] =
        &[TruthState::HET_REF_VAR1, TruthState::HET_VAR1_VAR2];
    pub const HOM_VAR_TRUTH_STATES: &'static [TruthState] = &[TruthState::HOM_VAR1];
    pub const VAR_TRUTH_STATES: &'static [TruthState] = &[
        TruthState::HET_REF_VAR1,
        TruthState::HET_VAR1_VAR2,
        TruthState::HOM_VAR1,
        TruthState::HOM_REF,
        TruthState::MISSING,
    ];
    pub const HOM_REF_CALL_STATES: &'static [CallState] = &[CallState::HOM_REF];
    pub const HET_CALL_STATES: &'static [CallState] = &[
        CallState::HET_REF_VAR1,
        CallState::HET_REF_VAR2,
        CallState::HET_REF_VAR3,
        CallState::HET_VAR1_VAR2,
        CallState::HET_VAR1_VAR3,
        CallState::HET_VAR3_VAR4,
    ];
    pub const HOM_VAR_CALL_STATES: &'static [CallState] = &[
        CallState::HOM_VAR1,
        CallState::HOM_VAR2,
        CallState::HOM_VAR3,
    ];
    pub const VAR_CALL_STATES: &'static [CallState] = &[
        CallState::HET_REF_VAR1,
        CallState::HET_REF_VAR2,
        CallState::HET_REF_VAR3,
        CallState::HET_VAR1_VAR2,
        CallState::HET_VAR1_VAR3,
        CallState::HET_VAR3_VAR4,
        CallState::HOM_VAR1,
        CallState::HOM_VAR2,
        CallState::HOM_VAR3,
    ];

    pub fn new() -> Self {
        Self::default()
    }

    pub fn increment(&mut self, states: TruthAndCallStates) {
        self.incrementBy(states, 1.0);
    }

    pub fn incrementBy(&mut self, states: TruthAndCallStates, count: f64) {
        self.counter[states.truth_state as usize][states.call_state as usize] += count;
    }

    pub fn getCounterSize(&self) -> f64 {
        self.counter
            .iter()
            .flatten()
            .fold(0.0, |sum, count| sum + count)
    }

    pub fn validateCountsAgainstScheme(
        &self,
        scheme: &GenotypeConcordanceScheme,
    ) -> NativeResult<()> {
        let na = Self::getContingencyStateSet(GenotypeConcordanceScheme::NA);
        for truth in TruthState::ALL {
            for call in CallState::ALL {
                let pair = TruthAndCallStates::new(truth, call);
                if self.getCountFor(pair) > 0 {
                    let states = Self::getContingencyStateSet(
                        scheme
                            .getConcordanceStateArrayFor(pair)
                            .ok_or("java.lang.NullPointerException")?,
                    );
                    if na.is_subset(&states) {
                        return Err(exceptions::error(
                            "picard.PicardException",
                            format!(
                                "Found counts for an illegal set of states: [{}, {}]",
                                truth.name(),
                                call.name()
                            ),
                        )
                        .into());
                    }
                }
            }
        }
        Ok(())
    }

    fn getContingencyStateSet(states: &[ContingencyState]) -> HashSet<ContingencyState> {
        states.iter().copied().collect()
    }

    fn calculateGenotypeConcordanceUtil(
        &self,
        scheme: &GenotypeConcordanceScheme,
        missing_sites: bool,
        include_hom_ref: bool,
    ) -> NativeResult<f64> {
        let mut numerator = 0.0;
        let mut denominator = 0.0;
        scheme.validateScheme()?;
        for truth in TruthState::ALL {
            for call in CallState::ALL {
                if !missing_sites && self.isMissing(truth, call) {
                    continue;
                }
                if include_hom_ref || self.isVar(truth, call) {
                    let count = self.getCount(truth, call) as f64;
                    if truth.getCode() == call.getCode() {
                        numerator += count;
                    }
                    denominator += count;
                }
            }
        }
        Ok(if denominator > 0.0 {
            numerator / denominator
        } else {
            f64::NAN
        })
    }

    pub fn calculateGenotypeConcordance(
        &self,
        scheme: &GenotypeConcordanceScheme,
        missing_sites: bool,
    ) -> NativeResult<f64> {
        self.calculateGenotypeConcordanceUtil(scheme, missing_sites, true)
    }

    pub fn calculateNonRefGenotypeConcordance(
        &self,
        scheme: &GenotypeConcordanceScheme,
        missing_sites: bool,
    ) -> NativeResult<f64> {
        self.calculateGenotypeConcordanceUtil(scheme, missing_sites, false)
    }

    pub fn getSensitivity(
        &self,
        scheme: &GenotypeConcordanceScheme,
        truths: &[TruthState],
    ) -> NativeResult<f64> {
        let mut numerator = 0.0;
        let mut denominator = 0.0;
        scheme.validateScheme()?;
        for &truth in truths {
            for call in CallState::ALL {
                let pair = TruthAndCallStates::new(truth, call);
                let count = self.getCountFor(pair) as f64;
                for &state in scheme
                    .getConcordanceStateArrayFor(pair)
                    .ok_or("java.lang.NullPointerException")?
                {
                    if state == ContingencyState::TP {
                        numerator += count;
                        denominator += count;
                    } else if state == ContingencyState::FN {
                        denominator += count;
                    }
                }
            }
        }
        Ok(numerator / denominator)
    }

    pub fn Ppv(
        &self,
        scheme: &GenotypeConcordanceScheme,
        calls: &[CallState],
    ) -> NativeResult<f64> {
        let mut numerator = 0.0;
        let mut denominator = 0.0;
        scheme.validateScheme()?;
        for &call in calls {
            for truth in TruthState::ALL {
                let pair = TruthAndCallStates::new(truth, call);
                let count = self.getCountFor(pair) as f64;
                for &state in scheme
                    .getConcordanceStateArrayFor(pair)
                    .ok_or("java.lang.NullPointerException")?
                {
                    if state == ContingencyState::TP {
                        numerator += count;
                        denominator += count;
                    } else if state == ContingencyState::FP {
                        denominator += count;
                    }
                }
            }
        }
        Ok(numerator / denominator)
    }

    pub fn getSpecificity(
        &self,
        scheme: &GenotypeConcordanceScheme,
        truths: &[TruthState],
    ) -> NativeResult<f64> {
        let mut numerator = 0.0;
        let mut denominator = 0.0;
        scheme.validateScheme()?;
        for &truth in truths {
            for call in CallState::ALL {
                let pair = TruthAndCallStates::new(truth, call);
                let count = self.getCountFor(pair) as f64;
                for &state in scheme
                    .getConcordanceStateArrayFor(pair)
                    .ok_or("java.lang.NullPointerException")?
                {
                    if state == ContingencyState::TN {
                        numerator += count;
                        denominator += count;
                    } else if state == ContingencyState::FP {
                        denominator += count;
                    }
                }
            }
        }
        Ok(numerator / denominator)
    }

    pub fn getCount(&self, truth: TruthState, call: CallState) -> i64 {
        self.getCountFor(TruthAndCallStates::new(truth, call))
    }

    pub fn getCountFor(&self, states: TruthAndCallStates) -> i64 {
        // A Java (long) cast truncates, saturates and maps NaN to zero.
        self.counter[states.truth_state as usize][states.call_state as usize] as i64
    }

    pub fn isVar(&self, truth: TruthState, call: CallState) -> bool {
        matches!(
            truth,
            TruthState::HOM_VAR1 | TruthState::HET_REF_VAR1 | TruthState::HET_VAR1_VAR2
        ) || Self::VAR_CALL_STATES.contains(&call)
    }

    pub fn isMissing(&self, truth: TruthState, call: CallState) -> bool {
        truth == TruthState::MISSING || call == CallState::MISSING
    }

    pub fn getSumFor(&self, truths: &HashSet<TruthState>, calls: &HashSet<CallState>) -> i64 {
        let mut count = 0i64;
        for &truth in truths {
            for &call in calls {
                count = count.wrapping_add(self.getCount(truth, call));
            }
        }
        count
    }

    pub fn getSum(&self) -> i64 {
        self.getSumFor(
            &HashSet::from(TruthState::ALL),
            &HashSet::from(CallState::ALL),
        )
    }

    pub fn getContingencyStateCounts(
        &self,
        scheme: &GenotypeConcordanceScheme,
    ) -> NativeResult<BTreeMap<ContingencyState, i64>> {
        scheme.validateScheme()?;
        let mut counts = BTreeMap::from(ContingencyState::ALL.map(|state| (state, 0i64)));
        for truth in TruthState::ALL {
            for call in CallState::ALL {
                let pair = TruthAndCallStates::new(truth, call);
                for &state in scheme
                    .getConcordanceStateArrayFor(pair)
                    .ok_or("java.lang.NullPointerException")?
                {
                    let count = counts[&state].wrapping_add(self.getCountFor(pair));
                    counts.insert(state, count);
                }
            }
        }
        Ok(counts)
    }
}
