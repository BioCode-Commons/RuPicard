//! Port of `picard/annotation/LocusFunction.java` (owner: T29).

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum LocusFunction {
    Intergenic,
    Intronic,
    Utr,
    Coding,
}
