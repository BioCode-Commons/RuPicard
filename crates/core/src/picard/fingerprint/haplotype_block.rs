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
