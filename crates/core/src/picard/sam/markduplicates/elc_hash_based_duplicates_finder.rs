//! Port of `picard/sam/markduplicates/ElcHashBasedDuplicatesFinder.java` (owner: T16).
#![allow(non_snake_case)]
use super::elc_duplicates_finder::{DuplicateSearch, ElcDuplicatesFinder, Groups, bounds, null};
use super::estimate_library_complexity::PairedReadSequence;
use super::util::optical_duplicate_finder::OpticalDuplicateFinder;
use ruhtsjdk::htsjdk::samtools::util::fast_hash::FastHashMap;
use rupicard_jdk::java::lang::throwable::JResult;

pub struct ElcHashBasedDuplicatesFinder<'a> {
    base: ElcDuplicatesFinder<'a>,
    pub number_of_hashes_in_group: i32,
    pub min_read_len_in_group: i32,
    reads_by_hash_in_group: ReadsByHash,
}

// Equivalence: EQP-ELC-HASHES
/// Picard's map from a hash to the reads that have it, with all lists in one table.
#[derive(Default)]
struct ReadsByHash {
    /// The first and the second entry of each list.
    buckets: FastHashMap<i32, (usize, usize)>,
    /// A read, and the next entry of the same list.
    entries: Vec<(usize, usize)>,
    /// The number of the last search that found each read.
    seen: Vec<usize>,
    search: usize,
}
/// No entry.
const NONE: usize = usize::MAX;

impl<'a> ElcHashBasedDuplicatesFinder<'a> {
    pub fn new(
        rate: f64,
        limit: i32,
        prefix: i32,
        finder: Option<&'a OpticalDuplicateFinder>,
    ) -> Self {
        Self {
            base: ElcDuplicatesFinder::new(rate, limit, prefix, finder),
            number_of_hashes_in_group: -1,
            min_read_len_in_group: i32::MAX,
            reads_by_hash_in_group: ReadsByHash::default(),
        }
    }
    fn getSimilarReads(&mut self, pattern: &PairedReadSequence, candidates: &mut Vec<usize>) {
        // Deduplicate by object identity. Iterate candidates in encounter order.
        candidates.clear();
        let reads = &mut self.reads_by_hash_in_group;
        reads.search += 1;
        for key in pattern.all_hashes() {
            let (first, second) = reads.buckets[key];
            if second == NONE {
                continue;
            }
            let mut entry = first;
            while entry != NONE {
                let (index, next) = reads.entries[entry];
                if std::mem::replace(&mut reads.seen[index], reads.search) != reads.search {
                    candidates.push(index);
                }
                entry = next;
            }
        }
    }
    fn populateDupCandidates(&mut self, rows: &[PairedReadSequence], slots: &[Option<usize>]) {
        let reads = &mut self.reads_by_hash_in_group;
        reads.buckets.clear();
        reads.entries.clear();
        reads.seen.clear();
        reads.seen.resize(rows.len(), 0);
        reads.search = 0;
        // Picard shares buckets across mate numbers and offsets. From the last read to the
        // first, each entry goes to the front of its bucket.
        for &idx in slots.iter().rev().flatten() {
            for &key in rows[idx].all_hashes().rev() {
                let entry = reads.entries.len();
                let bucket = reads.buckets.entry(key).or_insert((NONE, NONE));
                reads.entries.push((idx, bucket.0));
                *bucket = (entry, bucket.0);
            }
        }
    }
    fn fillHashValues(
        &self,
        rows: &mut [PairedReadSequence],
        slots: &[Option<usize>],
    ) -> JResult<()> {
        for &idx in slots.iter().flatten() {
            rows[idx].initHashes(
                self.number_of_hashes_in_group,
                self.base.min_identical_bases,
                self.min_read_len_in_group,
            )?;
        }
        Ok(())
    }
    fn initHashLength(
        &mut self,
        rows: &[PairedReadSequence],
        slots: &[Option<usize>],
    ) -> JResult<()> {
        // These extrema survive subsequent calls, even calls that later fail.
        for slot in slots {
            let idx = slot.ok_or_else(null)?;
            let pair = rows.get(idx).ok_or_else(bounds)?.reads()?;
            let len = self.base.minLength(pair[0], pair[1]);
            let hashes = ((f64::from(len.wrapping_sub(self.base.min_identical_bases))
                * self.base.max_diff_rate) as i32)
                .wrapping_add(1);
            self.number_of_hashes_in_group = self.number_of_hashes_in_group.max(hashes);
            self.min_read_len_in_group = self.min_read_len_in_group.min(len);
        }
        Ok(())
    }
    fn isDuplicate(&self, lhs: &PairedReadSequence, rhs: &PairedReadSequence) -> JResult<bool> {
        if std::ptr::eq(lhs, rhs) {
            return Ok(false);
        }
        let (a, b) = (lhs.reads()?, rhs.reads()?);
        let len = self
            .base
            .minLength(a[0], b[0])
            .wrapping_add(self.base.minLength(a[1], b[1]));
        let limit = (f64::from(len) * self.base.max_diff_rate).floor() as i32;
        let (ha, hb) = (lhs.hashes.as_deref(), rhs.hashes.as_deref());
        let (ha, hb) = (ha.ok_or_else(null)?, hb.ok_or_else(null)?);
        let compare = |i: usize| self.compareReadToRead(a[i], &ha[i], b[i], &hb[i], limit);
        let first = compare(0)?;
        if first > limit {
            return Ok(false);
        }
        Ok(first.wrapping_add(compare(1)?) <= limit)
    }
    fn compareReadToRead(
        &self,
        a: &[u8],
        ha: &[i32],
        b: &[u8],
        hb: &[i32],
        limit: i32,
    ) -> JResult<i32> {
        let length = self.base.minLength(a, b);
        let mut errors = 0i32;
        for (k, (x, y)) in ha.iter().zip(hb).enumerate() {
            // An equal hash skips the entire stripe, including collisions.
            if x != y {
                errors = errors.wrapping_add(self.compareHashes(a, b, k as i32)?);
                if errors > limit {
                    return Ok(errors);
                }
            }
        }
        if length > self.min_read_len_in_group {
            errors =
                errors.wrapping_add(Self::compareTails(a, b, self.min_read_len_in_group, length));
        }
        Ok(errors)
    }
    fn compareHashes(&self, a: &[u8], b: &[u8], k: i32) -> JResult<i32> {
        let mut i = self.base.min_identical_bases.wrapping_add(k);
        let mut errors = 0i32;
        while i < self.min_read_len_in_group {
            let j = usize::try_from(i).map_err(|_| bounds())?;
            errors = errors.wrapping_add(i32::from(a[j] != b[j]));
            i = i.wrapping_add(self.number_of_hashes_in_group);
        }
        Ok(errors)
    }
    fn compareTails(a: &[u8], b: &[u8], start: i32, end: i32) -> i32 {
        let range = start as usize..end as usize;
        a[range.clone()]
            .iter()
            .zip(&b[range])
            .filter(|(x, y)| x != y)
            .count() as i32
    }
}
impl DuplicateSearch for ElcHashBasedDuplicatesFinder<'_> {
    fn searchDuplicates(
        &mut self,
        rows: &mut [PairedReadSequence],
        slots: &mut [Option<usize>],
        hist: &mut Groups,
    ) -> JResult<()> {
        self.initHashLength(rows, slots)?;
        self.fillHashValues(rows, slots)?;
        self.populateDupCandidates(rows, slots);
        let mut assigned = vec![false; rows.len()];
        let mut candidates = Vec::new();
        for &lhs in slots.iter().flatten() {
            if assigned[lhs] {
                continue;
            }
            let mut dupes = Vec::new();
            self.getSimilarReads(&rows[lhs], &mut candidates);
            for &rhs in &candidates {
                if !assigned[rhs] && self.isDuplicate(&rows[lhs], &rows[rhs])? {
                    dupes.push(rhs);
                }
            }
            for &rhs in &dupes {
                assigned[rhs] = true;
            }
            self.base.fillHistogram(hist, rows, lhs, &mut dupes)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    #[test]
    fn candidates_come_in_the_order_of_picards_lists() {
        let mut random = 3_u32;
        let mut below = |n: u32| {
            random = random.wrapping_mul(1_103_515_245).wrapping_add(12345);
            (random >> 16) % n
        };
        let mut finder = ElcHashBasedDuplicatesFinder::new(0.03, 0, 5, None);
        let mut found = Vec::new();
        for _ in 0..200 {
            // A read can have the same hash several times.
            let rows: Vec<_> = (0..1 + below(40))
                .map(|_| {
                    let mut pair = PairedReadSequence::new([None, None], None);
                    let mut hashes = || (0..3).map(|_| below(30) as i32).collect();
                    pair.hashes = Some(Box::new([hashes(), hashes()]));
                    pair
                })
                .collect();
            // Those of another library are not in the slots.
            let slots: Vec<_> = (0..rows.len()).filter(|_| below(4) > 0).map(Some).collect();
            let mut lists = HashMap::<i32, Vec<usize>>::new();
            for &row in slots.iter().flatten() {
                for &hash in rows[row].all_hashes() {
                    lists.entry(hash).or_default().push(row);
                }
            }
            finder.populateDupCandidates(&rows, &slots);
            for &row in slots.iter().flatten() {
                let mut expected = Vec::new();
                for hash in rows[row].all_hashes() {
                    for &other in lists[hash].iter().filter(|_| lists[hash].len() > 1) {
                        if !expected.contains(&other) {
                            expected.push(other);
                        }
                    }
                }
                finder.getSimilarReads(&rows[row], &mut found);
                assert_eq!(found, expected);
            }
        }
    }
}
