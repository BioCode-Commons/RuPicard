#![allow(non_snake_case)]
use super::interval_list_scatterer::{IntervalListScatterer, Split, whole};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::util::{Interval, IntervalList};
pub struct IntervalListScattererByIntervalCount;
impl IntervalListScatterer for IntervalListScattererByIntervalCount {
    fn intervalWeight(&self, _: &Interval) -> i64 {
        1
    }
    fn listWeight(&self, list: &IntervalList) -> i64 {
        i64::from(list.size())
    }
    fn takeSome(&self, i: Interval, ideal: i64, current: i64, _: f64) -> Split {
        whole(i, ideal.wrapping_sub(current) > 0)
    }
    fn deduceIdealSplitWeight(&self, list: &IntervalList, count: i32) -> NativeResult<i32> {
        Ok((list.size() / count).max(1))
    }
}
