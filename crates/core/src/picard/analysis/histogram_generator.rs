//! Port of `picard/analysis/HistogramGenerator.java` (owner: T10).
//!
//! Only the quality means are consumed by MeanQualityByCycle. The error
//! probability and LQ statistics belong to other commands.

use std::collections::BTreeMap;

use ruhtsjdk::htsjdk::samtools::SAMRecord;

use super::single_pass_sam_program::ReadError;

#[derive(Clone, Default)]
struct Cycle {
    total: f64,
    count: i64,
}

#[derive(Default)]
pub(super) struct HistogramGenerator {
    ends: [Vec<Cycle>; 2],
}

impl HistogramGenerator {
    pub(super) fn add(&mut self, rec: &SAMRecord, qualities: &[u8]) -> Result<(), ReadError> {
        let second = rec.getReadPairedFlag() && rec.getSecondOfPairFlag()?;
        let end = &mut self.ends[usize::from(second)];
        if end.len() < qualities.len() {
            end.resize(qualities.len(), Cycle::default());
        }
        for (i, &q) in qualities.iter().enumerate() {
            // QualityUtil's probability table only admits scores 0..=100.
            if q > 100 {
                return Err(ReadError::Bounds(i32::from(q as i8), 101));
            }
            let pos = if rec.getReadNegativeStrandFlag() {
                qualities.len() - 1 - i
            } else {
                i
            };
            end[pos].total += f64::from(q);
            end[pos].count = end[pos].count.wrapping_add(1);
        }
        Ok(())
    }

    pub(super) fn means(&self) -> BTreeMap<i32, f64> {
        let mut bins = BTreeMap::new();
        let mut offset = 0;
        // Picard tests the total on end one and the count on end two.
        // The last *emitted* first cycle is the offset of the second end.
        for (i, c) in self.ends[0].iter().enumerate() {
            if c.total > 0.0 {
                offset = (i as i32).wrapping_add(1);
                bins.insert(offset, c.total / c.count as f64);
            }
        }
        for (i, c) in self.ends[1].iter().enumerate() {
            if c.count > 0 {
                bins.insert(
                    offset.wrapping_add(i as i32).wrapping_add(1),
                    c.total / c.count as f64,
                );
            }
        }
        bins
    }
}
