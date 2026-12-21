//! Port of `picard/sam/markduplicates/ElcHashBasedDuplicatesFinder.java` (owner: T16).
#![allow(non_snake_case)]
use super::elc_duplicates_finder::{DuplicateSearch, ElcDuplicatesFinder, Groups, bounds, null};
use super::estimate_library_complexity::PairedReadSequence;
use super::util::optical_duplicate_finder::OpticalDuplicateFinder;
use rupicard_jdk::java::lang::throwable::JResult;
use std::collections::{HashMap, HashSet};

pub struct ElcHashBasedDuplicatesFinder<'a> {
    base: ElcDuplicatesFinder<'a>,
    pub number_of_hashes_in_group: i32,
    pub min_read_len_in_group: i32,
    reads_by_hash_in_group: HashMap<i32, Vec<usize>>,
}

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
            reads_by_hash_in_group: HashMap::new(),
        }
    }
    fn getSimilarReads(&self, pattern: &PairedReadSequence) -> Vec<usize> {
        // Deduplicate by object identity. Iterate candidates in encounter order.
        let mut seen = HashSet::new();
        let mut candidates = Vec::new();
        for key in pattern.hashes.iter().flatten().flatten() {
            let bucket = &self.reads_by_hash_in_group[key];
            if bucket.len() > 1 {
                for &index in bucket {
                    if seen.insert(index) {
                        candidates.push(index);
                    }
                }
            }
        }
        candidates
    }
    fn populateDupCandidates(&mut self, rows: &[PairedReadSequence], slots: &[Option<usize>]) {
        self.reads_by_hash_in_group.clear();
        // Picard shares buckets across mate numbers and offsets.
        for &idx in slots.iter().flatten() {
            for &key in rows[idx].hashes.iter().flatten().flatten() {
                self.reads_by_hash_in_group
                    .entry(key)
                    .or_default()
                    .push(idx);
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
        let compare = |i: usize| {
            self.compareReadToRead(
                a[i],
                lhs.hashes[i].as_deref().ok_or_else(null)?,
                b[i],
                rhs.hashes[i].as_deref().ok_or_else(null)?,
                limit,
            )
        };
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
        let mut assigned = HashSet::new();
        for &lhs in slots.iter().flatten() {
            if assigned.contains(&lhs) {
                continue;
            }
            let mut dupes = Vec::new();
            for rhs in self.getSimilarReads(&rows[lhs]) {
                if !assigned.contains(&rhs) && self.isDuplicate(&rows[lhs], &rows[rhs])? {
                    dupes.push(rhs);
                }
            }
            assigned.extend(dupes.iter().copied());
            self.base.fillHistogram(hist, rows, lhs, &mut dupes)?;
        }
        Ok(())
    }
}
