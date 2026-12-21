//! Port of `picard/fingerprint/Snp.java` (owner: U-FP).

use crate::helpers::hts_records::exception;
use rupicard_boundary::channel::{Channel, Fault, Transport};

#[derive(Clone)]
pub(super) struct Snp {
    pub chrom: String,
    pub pos: i32,
    pub name: String,
    pub alleles: [u8; 2],
    pub maf: f64,
    pub panels: String,
}

impl Snp {
    // Snp constructs the three DiploidGenotypes in this order. The
    // genotype lookup key is the sum in DiploidGenotype.fromBases.
    pub fn validate<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<(), Fault> {
        let [a, b] = self.alleles;
        self.alleles.make_ascii_uppercase();
        for (x, y) in [(a, a), (a, b), (b, b)] {
            let sum =
                i16::from(x.to_ascii_uppercase() as i8) + i16::from(y.to_ascii_uppercase() as i8);
            if !b"ACGT"
                .iter()
                .any(|&l| b"ACGT".iter().any(|&r| i16::from(l + r) == sum))
            {
                return Err(exception(
                    ch,
                    "java.lang.IllegalArgumentException",
                    Some(format!(
                        "Unknown genotype string [{}{}], any pair of ACTG case insensitive is acceptable",
                        char::from(x),
                        char::from(y)
                    )),
                ));
            }
        }
        Ok(())
    }

    pub fn genotype(&self, index: usize) -> String {
        let [a, b] = self.alleles;
        let [x, y] = match index {
            0 => [a, a],
            1 => [a.min(b), a.max(b)],
            _ => [b, b],
        };
        format!("{}{}", char::from(x), char::from(y))
    }

    pub fn allele_string(&self) -> String {
        format!(
            "{}{}",
            char::from(self.alleles[0]),
            char::from(self.alleles[1].to_ascii_lowercase())
        )
    }
}

/*
 * The MIT License
 *
 * Copyright (c) 2010 The Broad Institute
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

use crate::picard::fingerprint::{
    diploid_genotype::DiploidGenotype, diploid_haplotype::DiploidHaplotype,
};
use ruhtsjdk::htsjdk::{
    samtools::util::{Interval, StringUtil},
    variant::variantcontext::Allele,
};
use rupicard_jdk::java::lang::{
    j_str::{JStr, LoneSurrogate},
    throwable::{JResult, JavaException},
};
use std::{any::Any, cell::RefCell, rc::Rc, sync::OnceLock};

pub type SharedPanels = Rc<RefCell<Vec<Option<Rc<JStr>>>>>;

/// Native Snp objects retain the original strings and share their panel list
/// with callers and flipped copies. Coordinates alone determine equality.
#[derive(Debug)]
pub struct NativeSnp {
    name: Option<Rc<JStr>>,
    chrom: Option<Rc<JStr>>,
    pos: i32,
    allele1: u8,
    allele2: u8,
    maf: f64,
    fingerprint_panels: SharedPanels,
    genotypes: [DiploidGenotype; 3],
}

fn null(message: &str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(message.into()),
    }
}

// HTSJDK returns the same immutable allele object on repeated calls for
// a single base. Keep those identities while allocating a fresh result list.
fn alternate(base: u8) -> JResult<&'static Allele> {
    static ALLELES: [OnceLock<Allele>; 256] = [const { OnceLock::new() }; 256];
    let allele = Allele::createAlternateByte(base).map_err(|e| JavaException {
        class: e.className(),
        message: Some(e.getMessage().into()),
    })?;
    Ok(ALLELES[usize::from(base)].get_or_init(|| allele))
}

#[allow(non_snake_case)]
impl NativeSnp {
    pub fn new(
        name: Option<Rc<JStr>>,
        chrom: Option<Rc<JStr>>,
        pos: i32,
        allele1: u8,
        allele2: u8,
        maf: f64,
        fingerprint_panels: Option<SharedPanels>,
    ) -> JResult<Self> {
        Ok(Self {
            name,
            chrom,
            pos,
            allele1: StringUtil::toUpperCase(allele1),
            allele2: StringUtil::toUpperCase(allele2),
            maf,
            fingerprint_panels: fingerprint_panels.unwrap_or_default(),
            genotypes: [
                DiploidGenotype::from_pair(allele1, allele1)?,
                DiploidGenotype::from_pair(allele1, allele2)?,
                DiploidGenotype::from_pair(allele2, allele2)?,
            ],
        })
    }
    pub fn flip(&self) -> JResult<Self> {
        Self::new(
            self.name.clone(),
            self.chrom.clone(),
            self.pos,
            self.allele2,
            self.allele1,
            1.0 - self.maf,
            Some(self.fingerprint_panels.clone()),
        )
    }
    pub fn getName(&self) -> Option<Rc<JStr>> {
        self.name.clone()
    }
    pub fn getChrom(&self) -> Option<Rc<JStr>> {
        self.chrom.clone()
    }
    pub fn getPos(&self) -> i32 {
        self.pos
    }
    pub fn getAllele1(&self) -> u8 {
        self.allele1
    }
    pub fn getAllele2(&self) -> u8 {
        self.allele2
    }
    pub fn getAlleles(&self) -> JResult<Vec<&'static Allele>> {
        Ok(vec![
            alternate(self.getAllele1())?,
            alternate(self.getAllele2())?,
        ])
    }
    pub fn getMaf(&self) -> f64 {
        self.maf
    }
    pub fn getFingerprintPanels(&self) -> SharedPanels {
        self.fingerprint_panels.clone()
    }
    pub fn getHomozygousAllele1Genotype(&self) -> DiploidGenotype {
        self.genotypes[0]
    }
    pub fn getHeterogyzousGenotype(&self) -> DiploidGenotype {
        self.genotypes[1]
    }
    pub fn getHomozygousAllele2Genotype(&self) -> DiploidGenotype {
        self.genotypes[2]
    }
    pub fn getGenotype(&self, haplotype: Option<DiploidHaplotype>) -> JResult<DiploidGenotype> {
        let haplotype=haplotype.ok_or_else(||null(
            "Cannot invoke \"picard.fingerprint.DiploidHaplotype.ordinal()\" because \"haplotype\" is null"
        ))?;
        Ok(self.genotypes[haplotype.ordinal() as usize])
    }
    pub fn indexOf(&self, gt: Option<DiploidGenotype>) -> JResult<i32> {
        self.genotypes
            .iter()
            .position(|g| Some(*g) == gt)
            .map(|i| i as i32)
            .ok_or_else(|| JavaException {
                class: "java.lang.IllegalArgumentException",
                message: Some(
                    format!(
                        "Genotype {} is not valid for this SNP.",
                        gt.map_or("null", DiploidGenotype::name)
                    )
                    .into(),
                ),
            })
    }
    pub fn getAlleleString(&self) -> String {
        StringUtil::bytesToString(&[self.allele1, StringUtil::toLowerCase(self.allele2)])
    }
    pub fn compareTo(&self, that: Option<&Self>) -> JResult<i32> {
        let that =
            that.ok_or_else(|| null("Cannot read field \"chrom\" because \"that\" is null"))?;
        let left = self.chrom.as_ref().ok_or_else(|| {
            null("Cannot invoke \"String.compareTo(String)\" because \"this.chrom\" is null")
        })?;
        let right = that
            .chrom
            .as_ref()
            .ok_or_else(|| null("Cannot read field \"value\" because \"anotherString\" is null"))?;
        // String.compareTo returns a code-unit or length difference, and
        // Picard subtracts integer positions with Java overflow semantics.
        for (&a, &b) in left.as_units().iter().zip(right.as_units()) {
            if a != b {
                return Ok(i32::from(a) - i32::from(b));
            }
        }
        let cmp = left.length().wrapping_sub(right.length());
        Ok(if cmp == 0 {
            self.pos.wrapping_sub(that.pos)
        } else {
            cmp
        })
    }
    pub fn equals(&self, other: Option<&dyn Any>) -> JResult<bool> {
        let Some(that) = other.and_then(|o| o.downcast_ref::<Self>()) else {
            return Ok(false);
        };
        Ok(std::ptr::eq(self, that) || self.compareTo(Some(that))? == 0)
    }
    pub fn hashCode(&self) -> JResult<i32> {
        let chrom = self.chrom.as_ref().ok_or_else(|| {
            null("Cannot invoke \"String.hashCode()\" because \"this.chrom\" is null")
        })?;
        Ok(chrom.hashCode().wrapping_mul(31).wrapping_add(self.pos))
    }
    pub fn toString(&self) -> JStr {
        let mut text = self
            .chrom
            .as_deref()
            .cloned()
            .unwrap_or_else(|| JStr::from("null"));
        text.push_str(":");
        text.push_jstr(&JStr::valueOf_int(self.pos));
        text
    }
    pub fn getContig(&self) -> Option<Rc<JStr>> {
        self.chrom.clone()
    }
    pub fn getStart(&self) -> i32 {
        self.pos
    }
    pub fn getEnd(&self) -> i32 {
        self.pos
    }

    /// Produce a RuHTSJDK Locatable for contigs expressible as a UTF-8 string.
    /// The getters above also preserve unmatched Java UTF-16 units.
    pub fn to_interval(&self) -> Result<Interval, LoneSurrogate> {
        let contig = self
            .chrom
            .as_deref()
            .map(JStr::to_rust_string)
            .transpose()?;
        Ok(Interval::new(
            contig.as_deref(),
            self.getStart(),
            self.getEnd(),
        ))
    }
}

#[cfg(test)]
mod native_snp_tests {
    use super::*;
    #[test]
    fn swap_keeps_shared_references_but_returns_fresh_lists() {
        let name = Rc::new(JStr::from("first"));
        let snp = NativeSnp::new(Some(name.clone()), None, 3, b'a', b'G', 0.25, None).unwrap();
        let flipped = snp.flip().unwrap();
        assert!(Rc::ptr_eq(&name, &flipped.getName().unwrap()));
        snp.getFingerprintPanels().borrow_mut().push(None);
        assert_eq!(flipped.getFingerprintPanels().borrow().len(), 1);
        assert_eq!(flipped.getMaf(), 0.75);
        assert_eq!(flipped.getAlleleString(), "Ga");
        let mut list = snp.getAlleles().unwrap();
        let g = list.pop().unwrap();
        assert!(std::ptr::eq(g, flipped.getAlleles().unwrap()[0]));
        assert_eq!(snp.getAlleles().unwrap().len(), 2);
        assert!(snp.equals(Some(&snp)).unwrap());
        assert!(snp.equals(Some(&flipped)).is_err());
    }
    #[test]
    fn coincident_genotypes_keep_the_first_index_and_defer_allele_validation() {
        let snp = NativeSnp::new(None, None, 0, b'b', b'B', f64::NAN, None).unwrap();
        assert_eq!(snp.getHeterogyzousGenotype(), DiploidGenotype::AC);
        assert_eq!(snp.indexOf(Some(DiploidGenotype::AC)).unwrap(), 0);
        assert_eq!(
            snp.getAlleles().unwrap_err().class,
            "java.lang.IllegalArgumentException"
        );
        assert_eq!(snp.toString(), "null:0");
    }
    #[test]
    fn compare_uses_raw_java_units_and_wrapping_subtraction() {
        let snp = |ch: u16, p| {
            NativeSnp::new(
                None,
                Some(Rc::new(JStr::from_units(vec![ch]))),
                p,
                b'A',
                b'T',
                0.5,
                None,
            )
            .unwrap()
        };
        let a = snp(0xd800, i32::MAX);
        let b = snp(0xd800, i32::MIN);
        assert_eq!(a.compareTo(Some(&b)).unwrap(), -1);
        assert_eq!(a.compareTo(Some(&snp(65, 0))).unwrap(), 0xd800 - 65);
        assert!(a.to_interval().is_err());
        assert_eq!(a.toString().as_units()[0], 0xd800);
        assert_eq!(snp(97, -1).to_interval().unwrap().getStart(), -1);
    }
}
