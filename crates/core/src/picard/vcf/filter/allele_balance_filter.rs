//! Port of `picard/vcf/filter/AlleleBalanceFilter.java` (owner: T28).

use super::variant_filter::VariantFilter;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{Allele, VariantContext},
    vcf::VCFFilterHeaderLine,
};
use std::collections::HashMap;

pub struct AlleleBalanceFilter {
    het_allele_balance: f64,
}

impl AlleleBalanceFilter {
    pub const AB_FILTER: &'static str = "AlleleBalance";

    pub fn new(het_allele_balance: f64) -> Self {
        Self { het_allele_balance }
    }
}

#[derive(Default)]
struct Counts {
    allele1: i32,
    allele2: i32,
}

#[allow(non_snake_case)]
impl VariantFilter for AlleleBalanceFilter {
    fn headerLines(&self) -> NativeResult<Vec<VCFFilterHeaderLine>> {
        Ok(vec![VCFFilterHeaderLine::new(
            Self::AB_FILTER,
            "Heterozygote allele balance below required threshold.",
        )?])
    }

    fn filter(&self, ctx: &VariantContext) -> NativeResult<Option<&str>> {
        if ctx
            .getHetCount()
            .map_err(|e| format!("{}: {e}", e.className()))?
            == 0
        {
            return Ok(None);
        }

        // Java groups by the full ordered allele list, even for unphased
        // genotypes. A polyploid call contributes only its first two depths.
        // Display bases are immutable snapshots even when another handle edits the array.
        type AlleleKey<'a> = (bool, &'a [u8]);
        let mut groups: HashMap<Vec<AlleleKey<'_>>, Counts> = HashMap::new();
        let mut key = Vec::new();
        for gt in ctx
            .getGenotypesOrderedByName()
            .map_err(|e| format!("{}: {e}", e.className()))?
        {
            if gt.isNoCall() || !gt.isHet() {
                continue;
            }
            let Some(ad) = gt.getAD() else { continue };
            let alleles = gt.getAlleles();
            key.clear();
            key.extend(
                alleles
                    .iter()
                    .map(|a| (a.isReference(), a.getDisplayBases())),
            );
            let counts = match groups.get_mut(&key) {
                Some(counts) => counts,
                None => groups.entry(std::mem::take(&mut key)).or_default(),
            };
            let depth = |allele: &Allele| {
                let index = ctx.getAlleleIndex(allele);
                ad.get(index as usize).copied().ok_or_else(|| {
                    format!("java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}", ad.len())
                })
            };
            // isHet() guarantees at least two alleles, but AD can be short.
            counts.allele1 = counts.allele1.wrapping_add(depth(&alleles[0])?);
            counts.allele2 = counts.allele2.wrapping_add(depth(&alleles[1])?);
        }

        for counts in groups.values() {
            let total = counts.allele1.wrapping_add(counts.allele2);
            if total > 0
                && f64::from(counts.allele1.min(counts.allele2)) / f64::from(total)
                    < self.het_allele_balance
            {
                return Ok(Some(Self::AB_FILTER));
            }
        }
        Ok(None)
    }
}
