#![allow(non_snake_case)]
use super::{
    interval_list_scatterer::{IntervalListScatterer, Split, whole},
    interval_list_scatterer_by_base_count::IntervalListScattererByBaseCount as Base,
};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::util::{Interval, IntervalList};
pub struct IntervalListScattererWithoutSubdivision;
impl IntervalListScattererWithoutSubdivision {
    pub(super) fn shouldIncludeInterval(ideal: i64, _: f64, size: i64) -> bool {
        size <= ideal
    }
    pub(super) fn take_with(
        i: Interval,
        ideal: i64,
        current: i64,
        projected: f64,
        admit: fn(i64, f64, i64) -> bool,
    ) -> Split {
        let size = current.wrapping_add(Base::intervalWeight(&i));
        whole(i, admit(ideal, projected, size))
    }
}
impl IntervalListScatterer for IntervalListScattererWithoutSubdivision {
    fn intervalWeight(&self, i: &Interval) -> i64 {
        Base::intervalWeight(i)
    }
    fn listWeight(&self, list: &IntervalList) -> i64 {
        Base::listWeight(list)
    }
    fn takeSome(&self, i: Interval, ideal: i64, current: i64, projected: f64) -> Split {
        Self::take_with(i, ideal, current, projected, Self::shouldIncludeInterval)
    }
    fn deduceIdealSplitWeight(&self, list: &IntervalList, count: i32) -> NativeResult<i32> {
        let width = Base::deduceIdealSplitWeight(list, count)?;
        Ok(width.max(list.iterator().map(Interval::length).max().unwrap_or(1)))
    }
}
