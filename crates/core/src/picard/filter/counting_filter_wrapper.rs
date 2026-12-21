//! Adapt a single-record filter without changing its short-circuit behavior.
use super::counting_filter::{CountingFilter, FilterCounts};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::SAMRecord;
pub struct CountingFilterWrapper<F> {
    counts: FilterCounts,
    wrapped: F,
}
impl<F: FnMut(&SAMRecord) -> NativeResult<bool>> CountingFilterWrapper<F> {
    pub fn new(wrapped: F) -> Self {
        Self {
            counts: FilterCounts::default(),
            wrapped,
        }
    }
}
#[allow(non_snake_case)]
impl<F: FnMut(&SAMRecord) -> NativeResult<bool>> CountingFilter for CountingFilterWrapper<F> {
    fn counts(&self) -> &FilterCounts {
        &self.counts
    }
    fn counts_mut(&mut self) -> &mut FilterCounts {
        &mut self.counts
    }
    fn reallyFilterOut(&mut self, r: &SAMRecord) -> NativeResult<bool> {
        (self.wrapped)(r)
    }
}
