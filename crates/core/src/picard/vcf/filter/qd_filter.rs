//! Port of `picard/vcf/filter/QdFilter.java` (owner: T28).

use super::variant_filter::VariantFilter;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::variant::{variantcontext::VariantContext, vcf::VCFFilterHeaderLine};

pub struct QdFilter {
    minimum_qd: f64,
}

impl QdFilter {
    pub const FILTER_NAME: &'static str = "LowQD";

    pub fn new(minimum_qd: f64) -> Self {
        Self { minimum_qd }
    }
}

#[allow(non_snake_case)]
impl VariantFilter for QdFilter {
    fn filter(&self, ctx: &VariantContext) -> NativeResult<Option<&str>> {
        let qd = ctx
            .getAttributeAsDouble("QD", -1.0)
            .map_err(|e| format!("{}: {e}", e.className()))?;
        Ok((qd >= 0.0 && qd < self.minimum_qd).then_some(Self::FILTER_NAME))
    }

    fn headerLines(&self) -> NativeResult<Vec<VCFFilterHeaderLine>> {
        Ok(vec![VCFFilterHeaderLine::new(
            Self::FILTER_NAME,
            "Site exhibits QD value below a hard limit.",
        )?])
    }
}
