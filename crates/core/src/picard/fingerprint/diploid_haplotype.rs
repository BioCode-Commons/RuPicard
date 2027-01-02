//! Port of `picard/fingerprint/DiploidHaplotype.java` (owner: U-FP).

#[allow(non_camel_case_types, clippy::upper_case_acronyms)]
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub enum DiploidHaplotype {
    AA,
    Aa,
    aa,
}

#[allow(non_snake_case)]
impl DiploidHaplotype {
    /// Return a fresh array. Reordering the caller's copy must not change ordinals.
    pub const fn values() -> [Self; 3] {
        [Self::AA, Self::Aa, Self::aa]
    }
    pub const fn name(self) -> &'static str {
        match self {
            Self::AA => "AA",
            Self::Aa => "Aa",
            Self::aa => "aa",
        }
    }
    pub const fn ordinal(self) -> i32 {
        self as i32
    }
}
impl std::fmt::Display for DiploidHaplotype {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}
