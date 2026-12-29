//! Port of `picard/util/VariantType.java` (owner: U-VCFUTIL).

use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::NativeResult;

#[allow(non_camel_case_types)]
#[derive(Debug, Clone, Copy, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub enum VariantType {
    SNP,
    insertion,
    deletion,
}

#[allow(non_snake_case)]
impl VariantType {
    pub const ALL: [Self; 3] = [Self::SNP, Self::insertion, Self::deletion];

    pub const fn ordinal(self) -> i32 {
        self as i32
    }

    pub const fn name(self) -> &'static str {
        match self {
            Self::SNP => "SNP",
            Self::insertion => "insertion",
            Self::deletion => "deletion",
        }
    }

    pub fn getVariantTypeFromOrdinal(ordinal: i32) -> NativeResult<Self> {
        Self::ALL.get(ordinal as usize).copied().ok_or_else(|| {
            exceptions::error(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!(
                    "Index {ordinal} out of bounds for length {}",
                    Self::ALL.len()
                ),
            )
            .into()
        })
    }
}
