//! Native counterpart of picard.filter.CountingMapQFilter.
use super::counting_filter::{CountingFilter, FilterCounts};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::SAMRecord;
#[derive(Default)]
pub struct CountingMapQFilter {
    counts: FilterCounts,
    minimum: i32,
}
impl CountingMapQFilter {
    pub fn new(minimum: i32) -> Self {
        Self {
            minimum,
            ..Default::default()
        }
    }
}
#[allow(non_snake_case)]
impl CountingFilter for CountingMapQFilter {
    fn counts(&self) -> &FilterCounts {
        &self.counts
    }
    fn counts_mut(&mut self) -> &mut FilterCounts {
        &mut self.counts
    }
    fn reallyFilterOut(&mut self, r: &SAMRecord) -> NativeResult<bool> {
        Ok(r.getMappingQuality() < self.minimum)
    }
}
