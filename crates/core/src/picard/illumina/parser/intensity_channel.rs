//! Port of `picard/illumina/parser/IntensityChannel.java` (owner: T33A).
// Copyright (c) 2011 The Broad Institute. See licenses/picard-LICENSE.txt.

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum IntensityChannel {
    A,
    C,
    G,
    T,
}

impl IntensityChannel {
    pub const VALUES: [Self; 4] = [Self::A, Self::C, Self::G, Self::T];
    pub const NUM_CHANNELS: i32 = Self::VALUES.len() as i32;

    pub fn ordinal(self) -> i32 {
        self as i32
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::A => "A",
            Self::C => "C",
            Self::G => "G",
            Self::T => "T",
        }
    }
}
