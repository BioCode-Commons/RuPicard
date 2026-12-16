//! The core's own counters, reported in the provenance record next to the
//! Java dispatcher's (`services`/`java_tally.services`,
//! `batch.sources`/`java_tally.sources`, `retained`). The harness requires
//! both sides to agree.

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

/// The Java dispatcher's counters (family 0, TALLY).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct JavaTally {
    /// Calls with a service or op outside 0..255.
    pub invalid_calls: i64,
    /// Calls per (service, op).
    pub calls: BTreeMap<(u8, u8), u64>,
    /// Record sources in first-seen order.
    pub sources: Vec<SourceCount>,
    /// Sessions opened.
    pub sessions_opened: u64,
    /// Sessions closed.
    pub sessions_closed: u64,
    /// Most handles live at once.
    pub peak_handles: u64,
    /// Handles live now.
    pub live_handles: u64,
    /// Most tokens live at once.
    pub peak_tokens: u64,
    /// Tokens live now.
    pub live_tokens: u64,
    /// Responses parked under a ticket and never fetched.
    pub undelivered_tickets: u64,
}
