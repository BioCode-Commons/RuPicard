//! Port of `picard/vcf/filter/GenotypeFilter.java` (owner: T28).

use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::variant::variantcontext::{Genotype, VariantContext};

pub trait GenotypeFilter {
    fn filter(&self, ctx: &VariantContext, gt: &Genotype) -> NativeResult<Option<&str>>;
}
