#![allow(non_snake_case)]
use super::interval_list_scatterer::{IntervalListScatterer, Split, whole};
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
    fn deduceIdealSplitWeight(&self, list: &IntervalList, count: i32) -> Result<i32, String> {
        Ok((list.size() / count).max(1))
    }
}
