//! Weight and split width shared by the three base-count policies.
#![allow(non_snake_case)]
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::util::{Interval, IntervalList};
pub struct IntervalListScattererByBaseCount;
impl IntervalListScattererByBaseCount {
    pub fn intervalWeight(i: &Interval) -> i64 {
        i64::from(i.length())
    }
    pub fn listWeight(list: &IntervalList) -> i64 {
        list.getBaseCount()
    }
    pub fn deduceIdealSplitWeight(list: &IntervalList, count: i32) -> NativeResult<i32> {
        // The quotient is narrowed to a Java int before the lower bound is applied.
        Ok((list.getUniqueBaseCount()?.div_euclid(i64::from(count)) as i32).max(1))
    }
}
