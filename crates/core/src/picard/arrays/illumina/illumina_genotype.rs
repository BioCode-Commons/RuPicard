//! Port of picard.arrays.illumina.IlluminaGenotype.
#![allow(non_snake_case)]

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub enum IlluminaGenotype {
    AA,
    AB,
    BB,
    NN,
}

impl IlluminaGenotype {
    pub const ALL: [Self; 4] = [Self::AA, Self::AB, Self::BB, Self::NN];
    const VALUES: [i16; Self::ALL.len()] = [
        Self::initCode(0),
        Self::initCode(1),
        Self::initCode(2),
        Self::initCode(3),
    ];

    const fn initCode(value: i32) -> i16 {
        value as i16
    }

    pub const fn value(self) -> i16 {
        Self::VALUES[self as usize]
    }
}
