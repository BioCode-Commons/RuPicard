//! Port of `picard/vcf/filter/DepthFilter.java` (owner: T28).

use super::genotype_filter::GenotypeFilter;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::variant::variantcontext::{Genotype, VariantContext};

pub struct DepthFilter {
    min_depth: i32,
}

impl DepthFilter {
    pub fn new(min_depth: i32) -> Self {
        Self { min_depth }
    }
}

impl GenotypeFilter for DepthFilter {
    fn filter(&self, _ctx: &VariantContext, gt: &Genotype) -> NativeResult<Option<&str>> {
        Ok((gt.getDP() < self.min_depth).then_some("LowDP"))
    }
}
