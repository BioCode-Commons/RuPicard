#![allow(non_snake_case)]
use super::{
    interval_list_scatterer::{IntervalListScatterer, Split, whole},
    interval_list_scatterer_by_base_count::IntervalListScattererByBaseCount as Base,
};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::util::{Interval, IntervalList};
pub struct IntervalListScattererWithSubdivision;
impl IntervalListScatterer for IntervalListScattererWithSubdivision {
    fn preprocessIntervalList(&self, input: &IntervalList) -> NativeResult<IntervalList> {
        Ok(input.uniqued()?)
    }
    fn intervalWeight(&self, i: &Interval) -> i64 {
        Base::intervalWeight(i)
    }
    fn listWeight(&self, list: &IntervalList) -> i64 {
        Base::listWeight(list)
    }
    fn deduceIdealSplitWeight(&self, list: &IntervalList, count: i32) -> NativeResult<i32> {
        Base::deduceIdealSplitWeight(list, count)
    }
    fn takeSome(&self, i: Interval, ideal: i64, current: i64, _: f64) -> Split {
        let amount = ideal.wrapping_sub(current);
        if amount >= self.intervalWeight(&i) {
            return whole(i, true);
        }
        if amount == 0 {
            return whole(i, false);
        }
        let pivot = i.getStart().wrapping_add(amount as i32);
        let piece = |a, b| {
            Some(Interval::withStrandAndName(
                i.getContig(),
                a,
                b,
                i.isNegativeStrand(),
                i.getName(),
            ))
        };
        (
            piece(i.getStart(), pivot.wrapping_sub(1)),
            piece(pivot, i.getEnd()),
        )
    }
}
