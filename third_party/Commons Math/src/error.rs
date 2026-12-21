// Adapted in Rust from Apache Commons Math 3.6.1. See LICENSE.txt and NOTICE.txt.
//! Errors returned by the numerical routines.
use std::fmt;
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MathError {
    NegativeTrials,
    Probability,
    NonPositiveSize,
    SampleTooLarge,
    LengthMismatch,
    TooFewBins,
    InvalidExpected,
    NegativeCount,
    Overflow,
    NoConvergence,
    NonFinite,
}
impl fmt::Display for MathError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NegativeTrials => "number of trials must be nonnegative",
            Self::Probability => "probability must lie in [0, 1]",
            Self::NonPositiveSize => "sample size must be positive",
            Self::SampleTooLarge => "sample size exceeds population size",
            Self::LengthMismatch => "bin counts differ",
            Self::TooFewBins => "at least two bins are required",
            Self::InvalidExpected => "expected counts must be finite and positive",
            Self::NegativeCount => "observed counts must be nonnegative",
            Self::Overflow => "result is out of range",
            Self::NoConvergence => "series or continued fraction failed to converge",
            Self::NonFinite => "non-finite arithmetic result",
        })
    }
}
impl std::error::Error for MathError {}
