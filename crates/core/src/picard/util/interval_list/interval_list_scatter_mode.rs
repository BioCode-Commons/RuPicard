//! Map Picard mode names to the matching scatterer and help text.
#![allow(non_snake_case)]
use super::interval_list_scatterer::IntervalListScatterer;
use super::interval_list_scatterer_by_interval_count::IntervalListScattererByIntervalCount;
use super::interval_list_scatterer_by_interval_count_with_distributed_remainder::IntervalListScattererByIntervalCountWithDistributedRemainder;
use super::interval_list_scatterer_with_subdivision::IntervalListScattererWithSubdivision;
use super::interval_list_scatterer_without_subdivision::IntervalListScattererWithoutSubdivision;
use super::interval_list_scatterer_without_subdivision_with_overflow::IntervalListScattererWithoutSubdivisionWithOverflow;
#[derive(Clone, Copy)]
pub struct IntervalListScatterMode {
    factory: fn() -> Box<dyn IntervalListScatterer>,
    doc: &'static str,
}
impl IntervalListScatterMode {
    fn new(factory: fn() -> Box<dyn IntervalListScatterer>, doc: &'static str) -> Self {
        Self { factory, doc }
    }
    pub fn getHelpDoc(&self) -> &'static str {
        self.doc
    }
    pub fn make(&self) -> Box<dyn IntervalListScatterer> {
        (self.factory)()
    }
    pub fn parse(name: &str) -> Result<Self, String> {
        Ok(match name {
            "INTERVAL_SUBDIVISION" => Self::new(
                || Box::new(IntervalListScattererWithSubdivision),
                "Scatter the interval list into similarly sized interval lists (by base count), breaking up intervals as needed.",
            ),
            "BALANCING_WITHOUT_INTERVAL_SUBDIVISION" => Self::new(
                || Box::new(IntervalListScattererWithoutSubdivision),
                "Scatter the interval list into similarly sized interval lists (by base count), but without breaking up intervals.",
            ),
            "BALANCING_WITHOUT_INTERVAL_SUBDIVISION_WITH_OVERFLOW" => Self::new(
                || Box::new(IntervalListScattererWithoutSubdivisionWithOverflow),
                "Scatter the interval list into similarly sized interval lists (by base count), but without breaking up intervals. Will overflow current interval list so that the remaining lists will not have too many bases to deal with.",
            ),
            "INTERVAL_COUNT" => Self::new(
                || Box::new(IntervalListScattererByIntervalCount),
                "Scatter the interval list into similarly sized interval lists (by interval count, not by base count). Resulting interval lists will contain the same number of intervals except for the last, which contains the remainder.",
            ),
            "INTERVAL_COUNT_WITH_DISTRIBUTED_REMAINDER" => Self::new(
                || Box::new(IntervalListScattererByIntervalCountWithDistributedRemainder),
                "Scatter the interval list into similarly sized interval lists (by interval count, not by base count). Resulting interval lists will contain similar number of intervals.",
            ),
            _ => return Err(format!("Unknown SUBDIVISION_MODE {name}")),
        })
    }
}
