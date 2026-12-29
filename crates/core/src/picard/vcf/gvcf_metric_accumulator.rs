//! Port of `picard/vcf/GvcfMetricAccumulator.java` (owner: T27).

#![allow(non_snake_case)]

use super::{
    calling_metric_accumulator::{CallingMetricAccumulator, CallingResult},
    processor::variant_processor::Accumulator,
};
use crate::helpers::exceptions;
use crate::picard::{
    cmdline::command_line_program::NativeResult, util::db_snp_bit_set_util::DbSnpBitSets,
};
use ruhtsjdk::htsjdk::variant::{variantcontext::VariantContext, vcf::VCFHeader};
use std::sync::Arc;

pub struct GvcfMetricAccumulator {
    inner: CallingMetricAccumulator,
    sample: Option<String>,
}

impl GvcfMetricAccumulator {
    pub fn new(dbsnp: Arc<DbSnpBitSets>) -> Self {
        Self {
            inner: CallingMetricAccumulator::new(dbsnp),
            sample: None,
        }
    }

    pub fn setup(&mut self, header: &VCFHeader) -> NativeResult<()> {
        let samples = header.getGenotypeSamples();
        let [sample] = samples else {
            return Err(exceptions::error(
                "java.lang.IllegalArgumentException",
                format!(
                    "Expected to have exactly 1 sample in a GVCF, found {}",
                    samples.len()
                ),
            )
            .into());
        };
        // Unlike the regular accumulator, a GVCF does not create a detail
        // for a sample with no qualifying genotype.
        self.sample = Some(sample.clone());
        Ok(())
    }
}

impl Accumulator<CallingResult> for GvcfMetricAccumulator {
    fn accumulate(&mut self, vc: VariantContext) -> NativeResult<()> {
        // Subsetting removes unused symbolic alleles such as <NON_REF>.
        let subset = match self.sample.as_deref() {
            Some(sample) => vc.subContextFromSample(sample),
            None => vc.subContextFromSamples(std::iter::empty::<&str>()),
        }?;
        self.inner.accumulate(subset)
    }

    fn result(&mut self) -> NativeResult<CallingResult> {
        self.inner.result()
    }
}
