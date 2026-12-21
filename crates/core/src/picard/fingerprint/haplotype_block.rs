//! Port of `picard/fingerprint/HaplotypeBlock.java` (owner: U-FP).

use super::snp::Snp;
use crate::picard::picard_exception::picard_exception;
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    wire::JavaString,
};

pub(super) struct Block {
    pub maf: f64,
    pub snps: Vec<Snp>,
}

impl Block {
    pub fn new(maf: f64) -> Self {
        Self {
            maf,
            snps: Vec::new(),
        }
    }

    // Keep the put history, including replacements, until the map
    // asks for snpsByName.values().
    pub fn add<T: Transport>(&mut self, ch: &mut Channel<T>, snp: Snp) -> Result<(), Fault> {
        if let Some(first) = self.snps.first()
            && first.chrom != snp.chrom
        {
            return Err(picard_exception(
                ch,
                &JavaString::of(&format!(
                    "Snp chromosome {} does not agree with chromosome of existing snp(s): {}",
                    snp.chrom, first.chrom
                )),
            ));
        }
        self.snps.push(snp);
        Ok(())
    }

    pub fn first(&self) -> &Snp {
        self.snps
            .iter()
            .min_by_key(|s| s.pos)
            .expect("database blocks have an anchor")
    }
    pub fn key(&self) -> super::fingerprint::BlockKey {
        let first = self.first();
        (first.chrom.encode_utf16().collect(), first.pos)
    }
}

// The Block carrier above remains in use by the pending fingerprint commands.
use crate::picard::{
    fingerprint::{
        diploid_genotype::DiploidGenotype, diploid_haplotype::DiploidHaplotype, snp::NativeSnp,
    },
    util::graph_utils::map_order,
};
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::{any::Any, cell::RefCell, collections::BTreeMap, rc::Rc};

#[derive(Default)]
struct ByName {
    named: BTreeMap<JStr, usize>,
    unnamed: Option<usize>,
    slots: Vec<Rc<NativeSnp>>,
}
impl ByName {
    fn at(&self, name: Option<&JStr>) -> Option<usize> {
        match name {
            Some(s) => self.named.get(s).copied(),
            None => self.unnamed,
        }
    }
    fn put(&mut self, snp: Rc<NativeSnp>) {
        let name = snp.getName();
        if let Some(index) = self.at(name.as_deref()) {
            self.slots[index] = snp;
        } else {
            let index = self.slots.len();
            match name {
                Some(s) => {
                    self.named.insert((*s).clone(), index);
                }
                None => self.unnamed = Some(index),
            }
            self.slots.push(snp);
        }
    }
}
/// Read-only live view. A new traversal sees later insertions and replacements.
#[derive(Clone, Default)]
pub struct SnpCollection(Rc<RefCell<ByName>>);
impl SnpCollection {
    pub fn size(&self) -> i32 {
        self.0.borrow().slots.len() as i32
    }
    pub fn values(&self) -> Vec<Rc<NativeSnp>> {
        let data = self.0.borrow();
        let keys: Vec<_> = data.slots.iter().map(|s| s.getName()).collect();
        let names: Vec<_> = keys.iter().map(Option::as_deref).collect();
        map_order(&names)
            .into_iter()
            .map(|n| data.slots[n].clone())
            .collect()
    }
}
pub struct HaplotypeBlock {
    maf: f64,
    snps: SnpCollection,
    frequencies: Rc<RefCell<[f64; 3]>>,
    first: Option<Rc<NativeSnp>>,
    chrom: Option<Rc<JStr>>,
    start: i32,
    end: i32,
}
fn block_error(class: &'static str, msg: impl Into<JStr>) -> JavaException {
    JavaException {
        class,
        message: Some(msg.into()),
    }
}
fn npe(msg: &str) -> JavaException {
    block_error("java.lang.NullPointerException", msg)
}
fn printable(s: Option<&JStr>) -> JStr {
    s.cloned().unwrap_or_else(|| "null".into())
}
#[allow(non_snake_case)]
impl HaplotypeBlock {
    pub fn new(maf: f64) -> Self {
        let major = 1.0 - maf;
        Self {
            maf,
            snps: SnpCollection::default(),
            frequencies: Rc::new(RefCell::new([major * major, major * maf * 2.0, maf * maf])),
            first: None,
            chrom: None,
            start: 0,
            end: 0,
        }
    }
    pub fn getHaplotypeFrequencies(&self) -> Rc<RefCell<[f64; 3]>> {
        self.frequencies.clone()
    }
    pub fn addSnp(&mut self, snp: Option<Rc<NativeSnp>>) -> JResult<()> {
        let snp = snp.ok_or_else(|| {
            npe(r#"Cannot invoke "picard.fingerprint.Snp.getChrom()" because "snp" is null"#)
        })?;
        if self.snps.size() == 0 {
            self.chrom = snp.getChrom();
            self.start = snp.getPos();
            self.end = snp.getPos();
            self.first = Some(snp.clone());
        } else {
            let chrom = self.chrom.as_deref().ok_or_else(|| {
                npe(r#"Cannot invoke "String.equals(Object)" because "this.chrom" is null"#)
            })?;
            if Some(chrom) != snp.getChrom().as_deref() {
                let mut message = JStr::from("Snp chromosome ");
                message.push_jstr(&printable(snp.getChrom().as_deref()));
                message.push_str(" does not agree with chromosome of existing snp(s): ");
                message.push_jstr(chrom);
                return Err(block_error("picard.PicardException", message));
            }
            if snp.getPos() < self.start {
                self.start = snp.getPos();
                self.first = Some(snp.clone());
            }
            self.end = self.end.max(snp.getPos());
        }
        // The original updates extrema before replacing by name. An old
        // anchor can survive even if the values view no longer contains it.
        self.snps.0.borrow_mut().put(snp);
        Ok(())
    }
    pub fn getSnp(&self, name: Option<&JStr>) -> Option<Rc<NativeSnp>> {
        let data = self.snps.0.borrow();
        data.at(name).map(|i| data.slots[i].clone())
    }
    pub fn getFirstSnp(&self) -> Option<Rc<NativeSnp>> {
        self.first.clone()
    }
    pub fn contains(&self, snp: Option<&NativeSnp>) -> JResult<bool> {
        let snp = snp.ok_or_else(|| {
            npe(r#"Cannot invoke "picard.fingerprint.Snp.getName()" because "snp" is null"#)
        })?;
        let Some(stored) = self.getSnp(snp.getName().as_deref()) else {
            return Ok(false);
        };
        let chrom=stored.getChrom().ok_or_else(||npe(r#"Cannot invoke "String.equals(Object)" because the return value of "picard.fingerprint.Snp.getChrom()" is null"#))?;
        Ok(Some(chrom) == snp.getChrom() && stored.getPos() == snp.getPos())
    }
    pub fn size(&self) -> i32 {
        self.snps.size()
    }
    pub fn getSnps(&self) -> SnpCollection {
        self.snps.clone()
    }
    pub fn getHaplotypeFrequency(&self, i: i32) -> JResult<f64> {
        self.frequencies
            .borrow()
            .get(i as usize)
            .copied()
            .ok_or_else(|| {
                block_error(
                    "java.lang.IllegalArgumentException",
                    format!("Illegal haplotype index {i}"),
                )
            })
    }
    pub fn getMaf(&self) -> f64 {
        self.maf
    }
    fn member<'a>(&self, snp: Option<&'a NativeSnp>) -> JResult<&'a NativeSnp> {
        if !self.contains(snp)? {
            let mut message = JStr::from("Snp is not part of haplotype ");
            message.push_jstr(&snp.expect("contains rejects null").toString());
            return Err(block_error("java.lang.IllegalArgumentException", message));
        }
        Ok(snp.expect("contains rejects null"))
    }
    pub fn getSnpGenotype(
        &self,
        snp: Option<&NativeSnp>,
        haplotype: Option<DiploidHaplotype>,
    ) -> JResult<DiploidGenotype> {
        self.member(snp)?.getGenotype(haplotype)
    }
    pub fn getDiploidHaplotype(
        &self,
        snp: Option<&NativeSnp>,
        gt: Option<DiploidGenotype>,
    ) -> JResult<DiploidHaplotype> {
        let index = self.member(snp)?.indexOf(gt)?;
        Ok(DiploidHaplotype::values()[index as usize])
    }
    pub fn compareTo(&self, other: Option<&Self>) -> JResult<i32> {
        let that =
            other.ok_or_else(|| npe(r#"Cannot read field "chrom" because "that" is null"#))?;
        let left = self.chrom.as_deref().ok_or_else(|| {
            npe(r#"Cannot invoke "String.compareTo(String)" because "this.chrom" is null"#)
        })?;
        let right = that
            .chrom
            .as_deref()
            .ok_or_else(|| npe(r#"Cannot read field "value" because "anotherString" is null"#))?;
        for (&a, &b) in left.as_units().iter().zip(right.as_units()) {
            if a != b {
                return Ok(i32::from(a) - i32::from(b));
            }
        }
        if left.length() != right.length() {
            return Ok(left.length() - right.length());
        }
        if self.start != that.start {
            return Ok(self.start.wrapping_sub(that.start));
        }
        Ok(self.end.wrapping_sub(that.end))
    }
    pub fn equals(&self, other: Option<&dyn Any>) -> JResult<bool> {
        let Some(that) = other.and_then(|o| o.downcast_ref::<Self>()) else {
            return Ok(false);
        };
        Ok(std::ptr::eq(self, that) || self.compareTo(Some(that))? == 0)
    }
    pub fn hashCode(&self) -> JResult<i32> {
        let c = self.chrom.as_deref().ok_or_else(|| {
            npe(r#"Cannot invoke "String.hashCode()" because "this.chrom" is null"#)
        })?;
        Ok(c.hashCode()
            .wrapping_mul(31)
            .wrapping_add(self.start)
            .wrapping_mul(31)
            .wrapping_add(self.end))
    }
    pub fn toString(&self) -> JStr {
        let mut output = printable(self.chrom.as_deref());
        output.push_str(&format!("[{}-{}]", self.start, self.end));
        output
    }
}
#[cfg(test)]
mod block_tests {
    use super::*;
    #[test]
    fn views_survive_replacement() {
        let mut block = HaplotypeBlock::new(0.25);
        let view = block.getSnps();
        let make = |pos| {
            Rc::new(
                NativeSnp::new(
                    None,
                    Some(Rc::new("chr1".into())),
                    pos,
                    b'A',
                    b'C',
                    0.4,
                    None,
                )
                .unwrap(),
            )
        };
        let (a, b) = (make(4), make(9));
        block.addSnp(Some(a.clone())).unwrap();
        block.addSnp(Some(b.clone())).unwrap();
        assert!(Rc::ptr_eq(&a, &block.getFirstSnp().unwrap()));
        assert!(Rc::ptr_eq(&b, &view.values()[0]));
        assert_eq!(view.size(), 1);
        assert_eq!(block.toString(), JStr::from("chr1[4-9]"));
    }
    #[test]
    fn frequencies_are_live_but_maf_is_fixed() {
        let block = HaplotypeBlock::new(0.25);
        let data = block.getHaplotypeFrequencies();
        assert_eq!(*data.borrow(), [0.5625, 0.375, 0.0625]);
        data.borrow_mut()[2] = 2.0;
        assert_eq!(block.getHaplotypeFrequency(2).unwrap(), 2.0);
        assert_eq!(block.getMaf(), 0.25);
    }
}
