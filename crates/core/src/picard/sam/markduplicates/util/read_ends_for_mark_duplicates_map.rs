//! Port of `picard/sam/markduplicates/util/ReadEndsForMarkDuplicatesMap.java` (owner: T15).

use crate::helpers::exceptions::Outcome;

/// Unmatched ends keyed by the mate's sequence index and the read-group/name key.
/// A disk-backed map may return a newly decoded record when the mate is found.
#[allow(non_snake_case)]
pub trait ReadEndsForMarkDuplicatesMap<V> {
    fn remove(&mut self, mate_sequence_index: i32, key: &str) -> Outcome<Option<V>>;
    fn put(&mut self, mate_sequence_index: i32, key: String, read_ends: V) -> Outcome<()>;
    fn size(&self) -> i32;
    fn sizeInRam(&self) -> i32;
}
