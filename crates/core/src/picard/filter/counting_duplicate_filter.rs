//! Native counterpart of picard.filter.CountingDuplicateFilter.
use super::counting_filter::{CountingFilter, FilterCounts};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::SAMRecord;
#[derive(Default)]
pub struct CountingDuplicateFilter {
    counts: FilterCounts,
}

#[allow(non_snake_case)]
impl CountingFilter for CountingDuplicateFilter {
    fn counts(&self) -> &FilterCounts {
        &self.counts
    }
    fn counts_mut(&mut self) -> &mut FilterCounts {
        &mut self.counts
    }
    fn reallyFilterOut(&mut self, r: &SAMRecord) -> NativeResult<bool> {
        Ok(r.getDuplicateReadFlag())
    }
}
