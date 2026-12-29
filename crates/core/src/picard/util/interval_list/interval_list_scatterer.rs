//! Picard's scatter policy. Each instance is stateless and reusable.
#![allow(non_snake_case)]
use super::interval_list_scatter::IntervalListScatter;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::util::{Interval, IntervalList};
pub type Split = (Option<Interval>, Option<Interval>);
pub(super) fn whole(i: Interval, include: bool) -> Split {
    if include {
        (Some(i), None)
    } else {
        (None, Some(i))
    }
}
pub trait IntervalListScatterer {
    fn scatter(&self, input: &IntervalList, count: i32) -> NativeResult<Vec<IntervalList>>
    where
        Self: Sized,
    {
        let source = IntervalListScatter::new(self, input, count)?;
        let mut iter = source.iterator()?;
        let mut parts = Vec::new();
        while iter.hasNext() {
            parts.push(iter.next()?);
        }
        Ok(parts)
    }
    fn preprocessIntervalList(&self, input: &IntervalList) -> NativeResult<IntervalList> {
        Ok(input.sorted()?)
    }
    fn intervalWeight(&self, interval: &Interval) -> i64;
    fn listWeight(&self, list: &IntervalList) -> i64;
    fn takeSome(&self, interval: Interval, ideal: i64, current: i64, projected: f64) -> Split;
    fn deduceIdealSplitWeight(&self, list: &IntervalList, count: i32) -> NativeResult<i32>;
}
