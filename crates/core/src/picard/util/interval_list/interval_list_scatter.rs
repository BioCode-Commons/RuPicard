//! Preserve the order in which each partition is constructed and written.
#![allow(non_snake_case)]
use super::interval_list_scatterer::IntervalListScatterer;
use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::util::{Interval, IntervalList};
pub struct IntervalListScatter<'a> {
    scatterer: &'a dyn IntervalListScatterer,
    intervals: IntervalList,
    count: i32,
}
impl<'a> IntervalListScatter<'a> {
    pub fn new(
        scatterer: &'a dyn IntervalListScatterer,
        intervals: &IntervalList,
        count: i32,
    ) -> NativeResult<Self> {
        if count < 1 {
            return Err(exceptions::error(
                "java.lang.IllegalArgumentException",
                "scatterCount < 1",
            )
            .into());
        }
        Ok(Self {
            scatterer,
            intervals: scatterer.preprocessIntervalList(intervals)?,
            count,
        })
    }
    pub fn iterator(&self) -> NativeResult<ScatterState<'a>> {
        ScatterState::new(self.scatterer, &self.intervals, self.count)
    }
}
// A cursor and at most one unconsumed suffix implement the source deque.
pub struct ScatterState<'a> {
    scatterer: &'a dyn IntervalListScatterer,
    input: IntervalList,
    cursor: usize,
    suffix: Option<Interval>,
    remaining: i64,
    ideal: i64,
    count: i32,
    returned: i32,
}
impl<'a> ScatterState<'a> {
    fn new(
        scatterer: &'a dyn IntervalListScatterer,
        input: &IntervalList,
        count: i32,
    ) -> NativeResult<Self> {
        // Picard preprocesses once in the iterable and again in the iterator.
        let input = scatterer.preprocessIntervalList(input)?;
        let ideal = i64::from(scatterer.deduceIdealSplitWeight(&input, count)?);
        let remaining = scatterer.listWeight(&input);
        Ok(Self {
            scatterer,
            input,
            cursor: 0,
            suffix: None,
            remaining,
            ideal,
            count,
            returned: 0,
        })
    }
    pub fn hasNext(&self) -> bool {
        self.suffix.is_some() || self.cursor < self.input.getIntervals().len()
    }
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> NativeResult<IntervalList> {
        if !self.hasNext() {
            return Err(exceptions::without_message("java.util.NoSuchElementException").into());
        }
        self.returned += 1;
        let mut part = IntervalList::new(
            self.input
                .getHeader()
                .tryClone()
                .map_err(|e| e.to_string())?,
        );
        let mut current = 0_i64;
        while self.hasNext() {
            let interval = self.suffix.take().unwrap_or_else(|| {
                let i = self.cursor;
                self.cursor += 1;
                self.input.getIntervals()[i].clone()
            });
            if self.returned == self.count {
                part.add(interval)?;
                part.addall(self.input.getIntervals()[self.cursor..].iter().cloned())?;
                self.cursor = self.input.getIntervals().len();
                break;
            }
            let projected =
                self.remaining.wrapping_sub(current) as f64 / f64::from(self.count - self.returned);
            let (take, rest) = self
                .scatterer
                .takeSome(interval, self.ideal, current, projected);
            self.suffix = rest;
            let Some(piece) = take else {
                self.remaining = self.remaining.wrapping_sub(current);
                return Ok(part);
            };
            current = current.wrapping_add(self.scatterer.intervalWeight(&piece));
            part.add(piece)?;
        }
        Ok(part)
    }
}
#[cfg(test)]
mod tests {
    use super::super::interval_list_scatter_mode::IntervalListScatterMode;
    use super::super::interval_list_scatterer_by_interval_count_with_distributed_remainder::IntervalListScattererByIntervalCountWithDistributedRemainder as Distributed;
    use super::*;
    fn list(lengths: &[i32]) -> IntervalList {
        let mut text = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:500\n");
        let mut start = 1;
        for len in lengths {
            let end = start + len - 1;
            text.push_str(&format!("chr1\t{start}\t{end}\t-\ti{start}\n"));
            start = end + 2;
        }
        IntervalList::fromReader(text.as_bytes()).unwrap()
    }
    #[test]
    fn split_sizes() {
        let input = list(&[2, 9, 9, 2, 2, 3, 3]);
        for (mode, expect) in [
            ("INTERVAL_SUBDIVISION", [10, 10, 10]),
            ("BALANCING_WITHOUT_INTERVAL_SUBDIVISION", [2, 9, 19]),
            (
                "BALANCING_WITHOUT_INTERVAL_SUBDIVISION_WITH_OVERFLOW",
                [11, 9, 10],
            ),
            ("INTERVAL_COUNT", [11, 11, 8]),
            ("INTERVAL_COUNT_WITH_DISTRIBUTED_REMAINDER", [20, 4, 6]),
        ] {
            let policy = IntervalListScatterMode::parse(mode).unwrap().make();
            let source = IntervalListScatter::new(policy.as_ref(), &input, 3).unwrap();
            let mut iter = source.iterator().unwrap();
            for n in expect {
                let part = iter.next().unwrap();
                assert_eq!(part.getBaseCount(), n, "{mode}");
                assert!(part.iterator().all(Interval::isNegativeStrand));
            }
            assert!(!iter.hasNext());
            assert!(iter.next().is_err());
        }
    }
    #[test]
    fn fractional_remainder() {
        for (n, expect) in [(6, [2, 2, 2]), (7, [3, 2, 2]), (8, [3, 3, 2])] {
            let parts = Distributed.scatter(&list(&vec![1; n]), 3).unwrap();
            assert_eq!(
                parts.iter().map(IntervalList::size).collect::<Vec<_>>(),
                expect
            );
        }
        assert!(Distributed.scatter(&list(&[]), 3).unwrap().is_empty());
        assert!(Distributed.scatter(&list(&[2]), 0).is_err());
    }
}
