//! Port of `picard/vcf/filter/VariantFilter.java` (owner: T28).

use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::variant::{variantcontext::VariantContext, vcf::VCFFilterHeaderLine};

#[allow(non_snake_case)]
pub trait VariantFilter {
    fn filter(&self, ctx: &VariantContext) -> NativeResult<Option<&str>>;
    fn headerLines(&self) -> NativeResult<Vec<VCFFilterHeaderLine>>;
}
