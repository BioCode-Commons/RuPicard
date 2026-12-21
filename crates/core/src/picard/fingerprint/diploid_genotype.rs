//! Port of `picard/fingerprint/DiploidGenotype.java` (owner: U-FP).

/*
 * The MIT License
 *
 * Copyright (c) 2009 The Broad Institute
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 */
use ruhtsjdk::htsjdk::samtools::util::StringUtil;
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::fmt;

/// The GELI ordinals depend on the original declaration order.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub struct DiploidGenotype {
    allele1: u8,
    allele2: u8,
}

fn invalid(message: impl Into<JStr>) -> JavaException {
    JavaException {
        class: "java.lang.IllegalArgumentException",
        message: Some(message.into()),
    }
}
fn null(message: &str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(message.into()),
    }
}

#[allow(non_snake_case)]
impl DiploidGenotype {
    pub const AA: Self = Self::new(b'A' as u16, b'A' as u16);
    pub const AC: Self = Self::new(b'A' as u16, b'C' as u16);
    pub const AG: Self = Self::new(b'A' as u16, b'G' as u16);
    pub const AT: Self = Self::new(b'A' as u16, b'T' as u16);
    pub const CC: Self = Self::new(b'C' as u16, b'C' as u16);
    pub const CG: Self = Self::new(b'C' as u16, b'G' as u16);
    pub const CT: Self = Self::new(b'C' as u16, b'T' as u16);
    pub const GG: Self = Self::new(b'G' as u16, b'G' as u16);
    pub const GT: Self = Self::new(b'G' as u16, b'T' as u16);
    pub const TT: Self = Self::new(b'T' as u16, b'T' as u16);

    pub const fn values() -> [Self; 10] {
        [
            Self::AA,
            Self::AC,
            Self::AG,
            Self::AT,
            Self::CC,
            Self::CG,
            Self::CT,
            Self::GG,
            Self::GT,
            Self::TT,
        ]
    }
    pub const fn ordinal(self) -> i32 {
        match self {
            Self::AA => 0,
            Self::AC => 1,
            Self::AG => 2,
            Self::AT => 3,
            Self::CC => 4,
            Self::CG => 5,
            Self::CT => 6,
            Self::GG => 7,
            Self::GT => 8,
            Self::TT => 9,
            _ => panic!("unknown DiploidGenotype declaration"),
        }
    }
    pub const fn name(self) -> &'static str {
        ["AA", "AC", "AG", "AT", "CC", "CG", "CT", "GG", "GT", "TT"][self.ordinal() as usize]
    }
    pub fn compareTo(self, other: Option<Self>) -> JResult<i32> {
        let other = other
            .ok_or_else(|| null("Cannot invoke \"Object.getClass()\" because \"other\" is null"))?;
        Ok(self.ordinal() - other.ordinal())
    }
    pub fn valueOf(name: Option<&JStr>) -> JResult<Self> {
        let name = name.ok_or_else(|| null("Name is null"))?;
        Self::values()
            .into_iter()
            .find(|v| name == v.name())
            .ok_or_else(|| {
                let mut text = JStr::from("No enum constant picard.fingerprint.DiploidGenotype.");
                text.push_jstr(name);
                invalid(text)
            })
    }

    pub fn fromBases(bases: Option<&[u8]>) -> JResult<Self> {
        let bases =
            bases.ok_or_else(|| null("Cannot read the array length because \"bases\" is null"))?;
        let [first, second] = bases else {
            return Err(invalid(format!(
                "bases must contain 2 and only 2 bases, it actually contained {}",
                bases.len()
            )));
        };
        Self::from_pair(*first, *second)
    }

    pub fn from_pair(first: u8, second: u8) -> JResult<Self> {
        // Picard looks up a sum of signed Java bytes. There is no preceding
        // isValidBase check, so e.g. B+B also resolves to AC.
        let sum = i16::from(StringUtil::toUpperCase(first) as i8)
            + i16::from(StringUtil::toUpperCase(second) as i8);
        Self::values()
            .into_iter()
            .find(|gt| i16::from(gt.allele1) + i16::from(gt.allele2) == sum)
            .ok_or_else(|| {
                invalid(format!(
                    "Unknown genotype string [{}], any pair of ACTG case insensitive is acceptable",
                    StringUtil::bytesToString(&[first, second])
                ))
            })
    }

    pub const fn isValidBase(base: u8) -> bool {
        matches!(StringUtil::toUpperCase(base), b'A' | b'C' | b'G' | b'T')
    }

    const fn new(allele1: u16, allele2: u16) -> Self {
        Self {
            allele1: allele1 as u8,
            allele2: allele2 as u8,
        }
    }
    pub const fn getAllele1(self) -> u8 {
        self.allele1
    }
    pub const fn getAllele2(self) -> u8 {
        self.allele2
    }
    pub const fn isHeterozygous(self) -> bool {
        self.allele1 != self.allele2
    }
    pub const fn isHomomozygous(self) -> bool {
        self.allele1 == self.allele2
    }
}
impl fmt::Display for DiploidGenotype {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

#[cfg(test)]
mod genotype_tests {
    use super::*;
    #[test]
    fn stable_ordinals_and_unique_keys() {
        let mut seen = std::collections::BTreeSet::new();
        for (i, g) in DiploidGenotype::values().into_iter().enumerate() {
            assert_eq!(g.ordinal(), i as i32);
            assert!(seen.insert(g.allele1 + g.allele2));
            assert_eq!(g.name().as_bytes(), [g.allele1, g.allele2]);
            assert_eq!(g, DiploidGenotype::from_pair(g.allele2, g.allele1).unwrap());
            assert_eq!(g.isHeterozygous(), !g.isHomomozygous());
        }
    }
    #[test]
    fn lookup_uses_signed_bytes_and_preserves_original_error_units() {
        assert!(!DiploidGenotype::isValidBase(b'b'));
        assert_eq!(
            DiploidGenotype::fromBases(Some(b"Bb")).unwrap(),
            DiploidGenotype::AC
        );
        let e = DiploidGenotype::from_pair(255, 131).unwrap_err();
        assert_eq!(
            e.message.unwrap(),
            "Unknown genotype string [\u{ff}\u{83}], any pair of ACTG case insensitive is acceptable"
        );
        assert_eq!(
            DiploidGenotype::fromBases(None).unwrap_err().class,
            "java.lang.NullPointerException"
        );
        assert_eq!(
            DiploidGenotype::fromBases(Some(b"CAT")).unwrap_err().class,
            "java.lang.IllegalArgumentException"
        );
    }
}
