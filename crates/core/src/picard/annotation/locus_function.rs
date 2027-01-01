//! Port of `picard/annotation/LocusFunction.java` (owner: T29).
#![allow(non_snake_case)]

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum LocusFunction {
    Intergenic,
    Intronic,
    Utr,
    Coding,
}

impl LocusFunction {
    pub const fn name(self) -> &'static str {
        match self {
            Self::Intergenic => "INTERGENIC",
            Self::Intronic => "INTRONIC",
            Self::Utr => "UTR",
            Self::Coding => "CODING",
        }
    }
}
impl std::fmt::Display for LocusFunction {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}
