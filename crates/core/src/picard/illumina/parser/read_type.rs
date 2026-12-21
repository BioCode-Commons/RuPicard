//! Port of `picard/illumina/parser/ReadType.java` (owner: T33A).

//! The enum order is part of the read-descriptor hash calculation.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum ReadType {
    T,
    B,
    M,
    S,
}

#[allow(non_upper_case_globals)]
impl ReadType {
    pub const Template: Self = Self::T;
    pub const Barcode: Self = Self::B;
    pub const MolecularIndex: Self = Self::M;
    pub const Skip: Self = Self::S;
    pub const VALUES: [Self; 4] = [Self::T, Self::B, Self::M, Self::S];

    pub fn ordinal(self) -> i32 {
        self as i32
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::T => "T",
            Self::B => "B",
            Self::M => "M",
            Self::S => "S",
        }
    }
}
