//! Port of `picard/util/IntervalList/IntervalListScatter.java` (owner: T06).

use super::interval_list_scatter_mode::Mode;
use crate::helpers::hts_intervals::unmapped;
use ruhtsjdk::htsjdk::samtools::util::IntervalList;
use rupicard_boundary::channel::Fault;

// Emit in order. A write failure must leave the earlier directories intact
// and occur before the next partition is constructed.
pub(crate) fn scatter(
    list: &IntervalList,
    count: i32,
    mode: Mode,
    mut emit: impl FnMut(&IntervalList) -> Result<(), Fault>,
) -> Result<(), Fault> {
    // Both the Iterable and its Iterator apply the scatterer's preprocessing.
    let first = mode.prepare(list).map_err(unmapped)?;
    let prepared = mode.prepare(&first).map_err(unmapped)?;
    drop(first);
    let ideal = mode.ideal(&prepared, count).map_err(unmapped)?;
    let mut remaining = mode.weight(&prepared);
    let mut source = prepared.iterator().cloned();
    let mut next = source.next();
    for index in 1..=count {
        if next.is_none() {
            break;
        }
        let mut part = IntervalList::new(prepared.getHeader().tryClone().map_err(unmapped)?);
        let mut current = 0_i64;
        while let Some(interval) = next.take() {
            if index == count {
                part.add(interval).map_err(unmapped)?;
                part.addall(&mut source).map_err(unmapped)?;
                break;
            }
            let projected = remaining.wrapping_sub(current) as f64 / f64::from(count - index);
            let (left, right) = mode.take(interval, ideal, current, projected);
            next = right.or_else(|| source.next());
            let Some(item) = left else {
                break;
            };
            current = current.wrapping_add(mode.weight_of(&item));
            part.add(item).map_err(unmapped)?;
        }
        remaining = remaining.wrapping_sub(current);
        emit(&part)?;
    }
    Ok(())
}
