#![allow(non_snake_case)]
use super::{
    interval_list_scatterer::{IntervalListScatterer, Split, whole},
    interval_list_scatterer_by_interval_count::IntervalListScattererByIntervalCount as Count,
};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::util::{Interval, IntervalList};
pub struct IntervalListScattererByIntervalCountWithDistributedRemainder;
impl IntervalListScatterer for IntervalListScattererByIntervalCountWithDistributedRemainder {
    fn intervalWeight(&self, i: &Interval) -> i64 {
        Count.intervalWeight(i)
    }
    fn listWeight(&self, list: &IntervalList) -> i64 {
        Count.listWeight(list)
    }
    fn takeSome(&self, i: Interval, _: i64, current: i64, projected: f64) -> Split {
        whole(i, projected > current as f64)
    }
    fn deduceIdealSplitWeight(&self, list: &IntervalList, count: i32) -> NativeResult<i32> {
        Count.deduceIdealSplitWeight(list, count)
    }
}
