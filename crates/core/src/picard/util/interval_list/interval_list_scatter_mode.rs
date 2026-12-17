//! Port of `picard/util/IntervalList/IntervalListScatterMode.java` (owner: T06).

use ruhtsjdk::htsjdk::samtools::util::{Interval, IntervalList};

// Each scatterer has its own admission test. Subdivision can also consume
// a prefix of an interval. All other modes take a whole interval or none.
#[derive(Copy, Clone, PartialEq, Eq)]
pub(crate) enum Mode {
    Subdivision,
    Balanced,
    Overflow,
    Count,
    Distributed,
}

impl Mode {
    pub(crate) fn parse(s: &str) -> Option<Self> {
        Some(match s {
            "INTERVAL_SUBDIVISION" => Self::Subdivision,
            "BALANCING_WITHOUT_INTERVAL_SUBDIVISION" => Self::Balanced,
            "BALANCING_WITHOUT_INTERVAL_SUBDIVISION_WITH_OVERFLOW" => Self::Overflow,
            "INTERVAL_COUNT" => Self::Count,
            "INTERVAL_COUNT_WITH_DISTRIBUTED_REMAINDER" => Self::Distributed,
            _ => return None,
        })
    }
    pub(super) fn prepare(self, list: &IntervalList) -> Result<IntervalList, String> {
        if self == Self::Subdivision {
            list.uniqued()
        } else {
            list.sorted()
        }
    }
    pub(super) fn weight(self, list: &IntervalList) -> i64 {
        match self {
            Self::Count | Self::Distributed => i64::from(list.size()),
            _ => list.getBaseCount(),
        }
    }
    pub(super) fn weight_of(self, i: &Interval) -> i64 {
        match self {
            Self::Count | Self::Distributed => 1,
            _ => i64::from(i.length()),
        }
    }
    pub(super) fn ideal(self, list: &IntervalList, splits: i32) -> Result<i64, String> {
        if matches!(self, Self::Count | Self::Distributed) {
            return Ok(i64::from((list.size() / splits).max(1)));
        }
        // Picard narrows the floor quotient to int before clamping it.
        let mut size = (list.getUniqueBaseCount()?.div_euclid(i64::from(splits)) as i32).max(1);
        if self != Self::Subdivision {
            size = size.max(list.iterator().map(Interval::length).max().unwrap_or(1));
        }
        Ok(i64::from(size))
    }
    pub(super) fn take(
        self,
        i: Interval,
        ideal: i64,
        current: i64,
        remaining: f64,
    ) -> (Option<Interval>, Option<Interval>) {
        let room = ideal.wrapping_sub(current);
        let length = i64::from(i.length());
        let take = match self {
            Self::Count => room > 0,
            Self::Distributed => remaining > current as f64,
            Self::Balanced => current.wrapping_add(length) <= ideal,
            Self::Overflow => current.wrapping_add(length) <= ideal || (ideal as f64) < remaining,
            Self::Subdivision if room < length && room != 0 => {
                let boundary = i.getStart().wrapping_add(room as i32);
                let part = |start, end| {
                    Interval::withStrandAndName(
                        i.getContig(),
                        start,
                        end,
                        i.isNegativeStrand(),
                        i.getName(),
                    )
                };
                return (
                    Some(part(i.getStart(), boundary.wrapping_sub(1))),
                    Some(part(boundary, i.getEnd())),
                );
            }
            Self::Subdivision => room >= length,
        };
        if take {
            (Some(i), None)
        } else {
            (None, Some(i))
        }
    }
}
