//! Counters for Rust transport calls, record batches and sessions.

use std::collections::BTreeMap;

/// Per record-source kind: batches, records, largest batch.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct SourceCount {
    /// Source kind (for example "reads").
    pub kind: String,
    /// Batches that carried records.
    pub batches: u64,
    /// Records carried.
    pub records: u64,
    /// Largest batch.
    pub largest: u64,
}

/// Counters.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Tally {
    /// Calls per (service, op), every transport call included (FETCH and
    /// REPLAY too).
    pub calls: BTreeMap<(u8, u8), u64>,
    /// Record sources in first-seen order.
    pub sources: Vec<SourceCount>,
    /// Sessions opened.
    pub sessions_opened: u64,
    /// Sessions closed.
    pub sessions_closed: u64,
}

impl Tally {
    /// Counts one call.
    pub fn call(&mut self, service: u8, op: u8) {
        *self.calls.entry((service, op)).or_insert(0) += 1;
    }

    /// Counts one batch of `records` records (`records` > 0) from a source of
    /// this kind.
    pub fn batch(&mut self, kind: &str, records: u64) {
        let i = match self.sources.iter().position(|s| s.kind == kind) {
            Some(i) => i,
            None => {
                self.sources.push(SourceCount {
                    kind: kind.to_string(),
                    ..SourceCount::default()
                });
                self.sources.len() - 1
            }
        };
        let s = &mut self.sources[i];
        s.batches += 1;
        s.records += records;
        s.largest = s.largest.max(records);
    }
}
