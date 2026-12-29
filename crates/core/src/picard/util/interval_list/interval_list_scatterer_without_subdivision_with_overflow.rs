#![allow(non_snake_case)]
use super::{
    interval_list_scatterer::{IntervalListScatterer, Split},
    interval_list_scatterer_without_subdivision::IntervalListScattererWithoutSubdivision as Balanced,
};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::util::{Interval, IntervalList};
pub struct IntervalListScattererWithoutSubdivisionWithOverflow;
impl IntervalListScattererWithoutSubdivisionWithOverflow {
    fn shouldIncludeInterval(ideal: i64, projected: f64, size: i64) -> bool {
        size <= ideal || (ideal as f64) < projected
    }
}
impl IntervalListScatterer for IntervalListScattererWithoutSubdivisionWithOverflow {
    fn intervalWeight(&self, i: &Interval) -> i64 {
        Balanced.intervalWeight(i)
    }
    fn listWeight(&self, list: &IntervalList) -> i64 {
        Balanced.listWeight(list)
    }
    fn takeSome(&self, i: Interval, ideal: i64, current: i64, projected: f64) -> Split {
        Balanced::take_with(i, ideal, current, projected, Self::shouldIncludeInterval)
    }
    fn deduceIdealSplitWeight(&self, list: &IntervalList, count: i32) -> NativeResult<i32> {
        Balanced.deduceIdealSplitWeight(list, count)
    }
}
