//! Port of `picard/sam/markduplicates/util/MemoryBasedReadEndsForMarkDuplicatesMap.java` (owner: T15).

use super::read_ends_for_mark_duplicates_map::ReadEndsForMarkDuplicatesMap;
use crate::helpers::exceptions;
use crate::helpers::exceptions::Outcome;
use rupicard_jdk::java::lang::throwable::JResult;
use std::collections::HashMap;

/// Query-name input keeps all unmatched ends in memory. Empty sequence maps
/// remain allocated after removal, just like the entries of Picard's ArrayList.
pub struct MemoryBasedReadEndsForMarkDuplicatesMap<V> {
    map_per_sequence: Vec<HashMap<String, V>>,
}

impl<V> Default for MemoryBasedReadEndsForMarkDuplicatesMap<V> {
    fn default() -> Self {
        Self {
            map_per_sequence: Vec::new(),
        }
    }
}

impl<V> MemoryBasedReadEndsForMarkDuplicatesMap<V> {
    fn sequence_index(&self, index: i32) -> JResult<usize> {
        usize::try_from(index).map_err(|_| {
            exceptions::error(
                "java.lang.IndexOutOfBoundsException",
                format!(
                    "Index {index} out of bounds for length {}",
                    self.map_per_sequence.len()
                ),
            )
        })
    }
}

#[allow(non_snake_case)]
impl<V> ReadEndsForMarkDuplicatesMap<V> for MemoryBasedReadEndsForMarkDuplicatesMap<V> {
    fn remove(&mut self, mate_sequence_index: i32, key: &str) -> Outcome<Option<V>> {
        let index = self.sequence_index(mate_sequence_index)?;
        Ok(self
            .map_per_sequence
            .get_mut(index)
            .and_then(|map| map.remove(key)))
    }

    fn put(&mut self, mate_sequence_index: i32, key: String, read_ends: V) -> Outcome<()> {
        let index = self.sequence_index(mate_sequence_index)?;
        if index >= self.map_per_sequence.len() {
            self.map_per_sequence.resize_with(index + 1, HashMap::new);
        }
        // The in-memory implementation replaces an existing entry for this key.
        self.map_per_sequence[index].insert(key, read_ends);
        Ok(())
    }

    fn size(&self) -> i32 {
        self.map_per_sequence
            .iter()
            .fold(0i32, |n, map| n.wrapping_add(map.len() as i32))
    }

    fn sizeInRam(&self) -> i32 {
        self.size()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn replacement_is_local_to_one_sequence() {
        struct End(i32);
        let mut memory = MemoryBasedReadEndsForMarkDuplicatesMap::default();
        let map: &mut dyn ReadEndsForMarkDuplicatesMap<End> = &mut memory;
        map.put(5, "rg:read".into(), End(10)).unwrap();
        map.put(1, "rg:read".into(), End(20)).unwrap();
        map.put(5, "rg:read".into(), End(30)).unwrap();
        assert_eq!((map.size(), map.sizeInRam()), (2, 2));
        assert!(map.remove(4, "rg:read").unwrap().is_none());
        assert!(map.remove(i32::MAX, "rg:read").unwrap().is_none());
        assert_eq!(map.remove(5, "rg:read").unwrap().unwrap().0, 30);
        assert!(map.remove(5, "rg:read").unwrap().is_none());
        assert_eq!(map.remove(1, "rg:read").unwrap().unwrap().0, 20);
        assert_eq!((map.size(), map.sizeInRam()), (0, 0));
    }

    #[test]
    fn negative_index_reports_allocated_sequence_count() {
        let mut map = MemoryBasedReadEndsForMarkDuplicatesMap::default();
        assert_eq!(
            map.remove(-1, "").unwrap_err().to_string(),
            "java.lang.IndexOutOfBoundsException: Index -1 out of bounds for length 0"
        );
        map.put(6, String::new(), 17).unwrap();
        assert_eq!(map.remove(6, "").unwrap(), Some(17));
        assert_eq!(
            map.put(i32::MIN, String::new(), 88)
                .unwrap_err()
                .to_string(),
            "java.lang.IndexOutOfBoundsException: Index -2147483648 out of bounds for length 7"
        );
        assert_eq!(map.size(), 0);
    }
}
