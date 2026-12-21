//! Port of `picard/vcf/filter/FisherStrandFilter.java` (owner: T28).

use super::variant_filter::VariantFilter;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::variant::{variantcontext::VariantContext, vcf::VCFFilterHeaderLine};

pub struct FisherStrandFilter {
    max_phred_scale_p_value: f64,
}

impl FisherStrandFilter {
    pub fn new(max_phred_scale_p_value: f64) -> Self {
        Self {
            max_phred_scale_p_value,
        }
    }
}

#[allow(non_snake_case)]
impl VariantFilter for FisherStrandFilter {
    fn headerLines(&self) -> NativeResult<Vec<VCFFilterHeaderLine>> {
        Ok(vec![VCFFilterHeaderLine::new(
            "StrandBias",
            "Site exhibits excessive allele/strand correlation.",
        )?])
    }

    fn filter(&self, ctx: &VariantContext) -> NativeResult<Option<&str>> {
        let fs = ctx
            .getAttributeAsDouble("FS", 0.0)
            .map_err(|e| format!("{}: {e}", e.className()))?;
        Ok((fs > self.max_phred_scale_p_value).then_some("StrandBias"))
    }
}
