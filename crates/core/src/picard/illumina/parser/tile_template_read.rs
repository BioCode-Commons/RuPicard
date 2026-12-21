//! Port of `picard/illumina/parser/TileTemplateRead.java` (owner: T33A).
// Copyright (c) 2014 The Broad Institute. See licenses/picard-LICENSE.txt.

/// The declaration order also determines the order of the two phasing maps.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum TileTemplateRead {
    First,
    Second,
}

impl TileTemplateRead {
    pub const FIRST: Self = Self::First;
    pub const SECOND: Self = Self::Second;
    pub const VALUES: [Self; 2] = [Self::FIRST, Self::SECOND];

    pub fn ordinal(self) -> i32 {
        self as i32
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::First => "FIRST",
            Self::Second => "SECOND",
        }
    }
}
