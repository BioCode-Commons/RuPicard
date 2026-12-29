//! Port of `picard/vcf/filter/AlleleBalanceFilter.java` (owner: T28).

use super::{super::vcf_utils::PlainCalls, variant_filter::VariantFilter};
use crate::helpers::exceptions;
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

    // Equivalence: EQP-PLAIN-CALLS
    fn filter(&self, ctx: &VariantContext) -> NativeResult<Option<&str>> {
        // Without AD no genotype counts.
        if PlainCalls::of(ctx).is_some() || ctx.getHetCount()? == 0 {
            return Ok(None);
        }

        // Java groups by the full ordered allele list, even for unphased
        // genotypes. A polyploid call contributes only its first two depths.
        // Display bases are immutable snapshots even when another handle edits the array.
        type AlleleKey<'a> = (bool, &'a [u8]);
        let mut groups: HashMap<Vec<AlleleKey<'_>>, Counts> = HashMap::new();
        let mut key = Vec::new();
        for gt in ctx.getGenotypesOrderedByName()? {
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
                    exceptions::error(
                        "java.lang.ArrayIndexOutOfBoundsException",
                        format!("Index {index} out of bounds for length {}", ad.len()),
                    )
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

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::variant::variantcontext::{GenotypeBuilder, VariantContextBuilder};

    #[test]
    fn polyploid_balance_groups_by_every_display_allele() {
        let call = |name: &str, third, depths: [i32; 4]| {
            GenotypeBuilder::new()
                .name(name)
                .alleles([Allele::REF_A, Allele::ALT_C, third])
                .AD(depths)
                .make()
        };
        let filter = AlleleBalanceFilter::new(0.3);
        for (third, expected) in [
            (Allele::SV_SIMPLE_DEL, None),
            (Allele::SV_SIMPLE_INS, Some(AlleleBalanceFilter::AB_FILTER)),
        ] {
            let ctx = VariantContextBuilder::new()
                .chr("1")
                .start(1)
                .stop(1)
                .alleles([
                    Allele::REF_A,
                    Allele::ALT_C,
                    Allele::SV_SIMPLE_DEL,
                    Allele::SV_SIMPLE_INS,
                ])
                .genotypeList([
                    call("a", Allele::SV_SIMPLE_DEL, [9, 1, 0, 0]),
                    call("b", third, [1, 9, 0, 0]),
                ])
                .make()
                .unwrap();
            assert_eq!(filter.filter(&ctx).unwrap(), expected);
        }
    }
}
