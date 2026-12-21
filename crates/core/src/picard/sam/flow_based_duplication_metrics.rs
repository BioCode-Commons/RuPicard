//! Flow-specific fields and overrides for picard.sam.FlowBasedDuplicationMetrics.
use super::{
    duplication_metrics::DuplicationMetrics,
    markduplicates::util::read_ends_for_mark_duplicates::ReadEndsForMarkDuplicates,
};
use crate::picard::{cmdline::command_line_program::NativeResult, util::math_util::divide};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, util::Histogram};
#[derive(Default, Debug, Clone)]
pub struct FlowBasedDuplicationMetrics {
    pub base: DuplicationMetrics,
    pub unpaired_with_tlen: i64,
    pub unpaired_dups_without_tlen: i64,
    pub unpaired_dups_with_tlen: i64,
    pub unpaired_dup_rate_without_tlen: Option<f64>,
    pub unpaired_dup_rate_with_tlen: Option<f64>,
}
#[allow(non_snake_case)]
impl FlowBasedDuplicationMetrics {
    pub fn calculateDerivedFields(&mut self) -> NativeResult<()> {
        self.base.calculateDerivedFields()?;
        self.unpaired_dup_rate_without_tlen = Some(divide(
            self.unpaired_dups_without_tlen as f64,
            self.base
                .unpaired_reads_examined
                .wrapping_sub(self.unpaired_with_tlen) as f64,
        ));
        self.unpaired_dup_rate_with_tlen = Some(divide(
            self.unpaired_dups_with_tlen as f64,
            self.unpaired_with_tlen as f64,
        ));
        Ok(())
    }
    pub fn calculateDerivedMetrics(&mut self) -> NativeResult<()> {
        self.calculateDerivedFields()
    }
    pub fn calculateRoiHistogram(&mut self) -> Option<Histogram<f64>> {
        if self.base.estimated_library_size.is_none() {
            self.calculateDerivedFields().ok()?;
            self.base.estimated_library_size?;
        }
        self.base.calculateRoiHistogram()
    }
    pub fn addDuplicateReadToMetrics(&mut self, rec: &SAMRecord) -> NativeResult<()> {
        self.base.addDuplicateReadToMetrics(rec)?;
        if !rec.isSecondaryOrSupplementary()
            && !rec.getReadUnmappedFlag()
            && (!rec.getReadPairedFlag() || rec.getMateUnmappedFlag()?)
        {
            let count = if ReadEndsForMarkDuplicates::isSingleEndReadKnownFragment(rec)? {
                &mut self.unpaired_dups_with_tlen
            } else {
                &mut self.unpaired_dups_without_tlen
            };
            *count = count.wrapping_add(1);
        }
        Ok(())
    }
    pub fn addReadToLibraryMetrics(&mut self, rec: &SAMRecord) -> NativeResult<()> {
        self.base.addReadToLibraryMetrics(rec)?;
        if ReadEndsForMarkDuplicates::isSingleEndReadKnownFragment(rec)? {
            self.unpaired_with_tlen = self.unpaired_with_tlen.wrapping_add(1)
        }
        Ok(())
    }
}
