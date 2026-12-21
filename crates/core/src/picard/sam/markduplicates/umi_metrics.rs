//! Port of picard/sam/markduplicates/UmiMetrics.java (owner: T17).
#![allow(non_snake_case)]

use crate::picard::util::math_util::LOG_4_BASE_E;
use ruhtsjdk::htsjdk::samtools::util::QualityUtil;
use rupicard_jdk::java::lang::{j_str::JStr, throwable::ThrowableRef};
use std::collections::BTreeMap;

pub(super) const COLUMNS: &str = concat!(
    "LIBRARY\tMEAN_UMI_LENGTH\tOBSERVED_UNIQUE_UMIS\tINFERRED_UNIQUE_UMIS\t",
    "OBSERVED_BASE_ERRORS\tDUPLICATE_SETS_IGNORING_UMI\tDUPLICATE_SETS_WITH_UMI\t",
    "OBSERVED_UMI_ENTROPY\tINFERRED_UMI_ENTROPY\tUMI_BASE_QUALITIES\tPCT_UMI_WITH_N"
);

// JStr keys preserve TreeMap's UTF-16 order, even for unpaired surrogates.
type Counts = BTreeMap<JStr, f64>;
#[derive(Default)]
pub struct UmiMetrics {
    pub LIBRARY: Option<JStr>,
    pub MEAN_UMI_LENGTH: f64,
    pub OBSERVED_UNIQUE_UMIS: i64,
    pub INFERRED_UNIQUE_UMIS: i64,
    pub OBSERVED_BASE_ERRORS: i64,
    pub DUPLICATE_SETS_IGNORING_UMI: i64,
    pub DUPLICATE_SETS_WITH_UMI: i64,
    pub OBSERVED_UMI_ENTROPY: f64,
    pub INFERRED_UMI_ENTROPY: f64,
    pub UMI_BASE_QUALITIES: f64,
    pub PCT_UMI_WITH_N: f64,
    observedUmis: Counts,
    inferredUmis: Counts,
    observedUmiBases: i64,
    observedUmiWithNs: i64,
    totalObservedUmisWithoutNs: i64,
}
impl UmiMetrics {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn with_library(library: Option<JStr>) -> Self {
        Self {
            LIBRARY: library,
            ..Self::default()
        }
    }
    #[allow(clippy::too_many_arguments)]
    pub fn with_values(
        library: Option<JStr>,
        length: f64,
        observed: i32,
        inferred: i32,
        errors: i32,
        without: i32,
        with: i32,
        inferred_entropy: f64,
        observed_entropy: f64,
        quality: f64,
        percent_n: f64,
    ) -> Self {
        Self {
            LIBRARY: library,
            MEAN_UMI_LENGTH: length,
            OBSERVED_UNIQUE_UMIS: observed.into(),
            INFERRED_UNIQUE_UMIS: inferred.into(),
            OBSERVED_BASE_ERRORS: errors.into(),
            DUPLICATE_SETS_IGNORING_UMI: without.into(),
            DUPLICATE_SETS_WITH_UMI: with.into(),
            OBSERVED_UMI_ENTROPY: observed_entropy,
            INFERRED_UMI_ENTROPY: inferred_entropy,
            UMI_BASE_QUALITIES: quality,
            PCT_UMI_WITH_N: percent_n,
            ..Self::default()
        }
    }
    pub fn calculateDerivedFields(&mut self) {
        self.OBSERVED_UNIQUE_UMIS = self.observedUmis.len() as i64;
        self.INFERRED_UNIQUE_UMIS = self.inferredUmis.len() as i64;
        let with_n = self.observedUmiWithNs as f64;
        self.PCT_UMI_WITH_N = with_n / (with_n + self.totalObservedUmisWithoutNs as f64);
        self.OBSERVED_UMI_ENTROPY = Self::effectiveNumberOfBases(&self.observedUmis);
        self.INFERRED_UMI_ENTROPY = Self::effectiveNumberOfBases(&self.inferredUmis);
        self.UMI_BASE_QUALITIES = QualityUtil::getPhredScoreFromErrorProbability(
            self.OBSERVED_BASE_ERRORS as f64 / self.observedUmiBases as f64,
        ) as f64;
    }
    pub fn addUmiObservation(
        &mut self,
        observed: Option<&JStr>,
        inferred: Option<&JStr>,
    ) -> Result<(), ThrowableRef> {
        let null = || ThrowableRef::message("java.lang.NullPointerException", None);
        let observed = observed.ok_or_else(null)?;
        *self.observedUmis.entry(observed.clone()).or_default() += 1.0;
        // If the second increment fails, Java has already changed the first bin.
        let inferred = inferred.ok_or_else(null)?;
        *self.inferredUmis.entry(inferred.clone()).or_default() += 1.0;
        self.observedUmiBases = self.observedUmiBases.wrapping_add(observed.length() as i64);
        self.totalObservedUmisWithoutNs = self.totalObservedUmisWithoutNs.wrapping_add(1);
        Ok(())
    }
    pub fn addUmiObservationN(&mut self) {
        self.observedUmiWithNs = self.observedUmiWithNs.wrapping_add(1);
    }
    fn effectiveNumberOfBases(observations: &Counts) -> f64 {
        let total = observations.values().fold(0.0, |acc, n| acc + n);
        // Collectors.summingDouble performs a compensated sequential reduction.
        let (mut sum, mut correction, mut plain) = (0.0, 0.0, 0.0);
        for n in observations.values() {
            let p = n / total;
            let value = -p * p.ln();
            let adjusted = value - correction;
            let next = sum + adjusted;
            correction = (next - sum) - adjusted;
            sum = next;
            plain += value;
        }
        let result = sum - correction;
        let entropy = if result.is_nan() && plain.is_infinite() {
            plain
        } else {
            result
        };
        entropy / LOG_4_BASE_E
    }
}
#[cfg(test)]
mod metric_tests {
    use super::*;
    #[test]
    fn empty_and_n_only_observations() {
        let mut m = UmiMetrics::new();
        m.calculateDerivedFields();
        assert!(m.PCT_UMI_WITH_N.is_nan());
        m.addUmiObservationN();
        m.calculateDerivedFields();
        assert_eq!(m.PCT_UMI_WITH_N, 1.0);
        assert_eq!(m.OBSERVED_UNIQUE_UMIS, 0);
    }
    #[test]
    fn constructors_keep_the_two_entropy_fields_in_java_order() {
        let mut m = UmiMetrics::with_values(None, 2.0, 4, 3, 1, 5, 7, 9.0, 11.0, 13.0, 0.25);
        assert_eq!(
            (m.INFERRED_UMI_ENTROPY, m.OBSERVED_UMI_ENTROPY),
            (9.0, 11.0)
        );
        for value in ["A-T", "A-G", "T-C", "G-T"] {
            assert!(
                m.addUmiObservation(Some(&JStr::from(value)), Some(&JStr::from("A-T")))
                    .is_ok()
            );
        }
        m.calculateDerivedFields();
        assert_eq!(m.OBSERVED_UMI_ENTROPY, 1.0);
        assert_eq!(m.INFERRED_UMI_ENTROPY, 0.0);
        assert_eq!(m.UMI_BASE_QUALITIES, 11.0);
    }
}
