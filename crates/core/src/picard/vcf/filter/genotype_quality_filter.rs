//! Port of `picard/vcf/filter/GenotypeQualityFilter.java` (owner: T28).

use super::genotype_filter::GenotypeFilter;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::variant::variantcontext::{Genotype, VariantContext};

pub struct GenotypeQualityFilter {
    min_gq: i32,
}

impl GenotypeQualityFilter {
    pub fn new(min_gq: i32) -> Self {
        Self { min_gq }
    }
}

impl GenotypeFilter for GenotypeQualityFilter {
    fn filter(&self, _ctx: &VariantContext, gt: &Genotype) -> NativeResult<Option<&str>> {
        Ok((gt.getGQ() < self.min_gq).then_some("LowGQ"))
    }
}
