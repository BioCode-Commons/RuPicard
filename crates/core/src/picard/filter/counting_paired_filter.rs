//! Native counterpart of picard.filter.CountingPairedFilter.
use super::counting_filter::{CountingFilter, FilterCounts};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::SAMRecord;
#[derive(Default)]
pub struct CountingPairedFilter {
    counts: FilterCounts,
}

#[allow(non_snake_case)]
impl CountingFilter for CountingPairedFilter {
    fn counts(&self) -> &FilterCounts {
        &self.counts
    }
    fn counts_mut(&mut self) -> &mut FilterCounts {
        &mut self.counts
    }
    fn reallyFilterOut(&mut self, r: &SAMRecord) -> NativeResult<bool> {
        Ok(!r.getReadPairedFlag() || r.getMateUnmappedFlag()?)
    }
}
