//! Port of `picard/sam/markduplicates/ElcDuplicatesFinder.java` (owner: T16).
#![allow(non_snake_case)]
use super::estimate_library_complexity::PairedReadSequence;
use super::util::optical_duplicate_finder::OpticalDuplicateFinder;
use crate::helpers::exceptions::without_message;
use crate::picard::sam::util::physical_location::PhysicalLocation;
use ruhtsjdk::htsjdk::samtools::util::Histogram;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};

pub struct Groups {
    pub duplication: Histogram<i32>,
    pub optical: Histogram<i32>,
}

impl Default for Groups {
    fn default() -> Self {
        Self {
            duplication: Histogram::new(),
            optical: Histogram::new(),
        }
    }
}

impl Groups {
    pub(super) fn summarize(self, minimum: i32) -> (Histogram<i32>, i64, i64, i64) {
        let (mut total, mut duplicates, mut optical) = (0, 0, 0);
        for &n in self.duplication.keySet() {
            let count = self.duplication.get(&n).unwrap().getValue() as i64;
            if count >= i64::from(minimum) {
                total += i64::from(n) * count;
                duplicates += i64::from(n - 1) * count;
                optical += self.optical.get(&n).map_or(0, |b| b.getValue() as i64);
            }
        }
        (self.duplication, total, duplicates, optical)
    }
}

pub(super) fn null() -> JavaException {
    without_message("java.lang.NullPointerException")
}
pub(super) fn bounds() -> JavaException {
    without_message("java.lang.ArrayIndexOutOfBoundsException")
}

/// Slots index a stable pool. Two slots may refer to the same object.
/// Direct comparison clears only the matched slot.
pub trait DuplicateSearch {
    fn searchDuplicates(
        &mut self,
        rows: &mut [PairedReadSequence],
        slots: &mut [Option<usize>],
        hist: &mut Groups,
    ) -> JResult<()>;
}

pub struct ElcDuplicatesFinder<'a> {
    pub max_read_length: i32,
    pub max_diff_rate: f64,
    pub min_identical_bases: i32,
    pub optical_duplicate_finder: Option<&'a OpticalDuplicateFinder>,
}

impl<'a> ElcDuplicatesFinder<'a> {
    pub fn new(
        rate: f64,
        limit: i32,
        prefix: i32,
        finder: Option<&'a OpticalDuplicateFinder>,
    ) -> Self {
        Self {
            max_read_length: if limit > 0 { limit } else { i32::MAX },
            max_diff_rate: rate,
            min_identical_bases: prefix,
            optical_duplicate_finder: finder,
        }
    }
    pub(super) fn fillHistogram(
        &self,
        hist: &mut Groups,
        rows: &[PairedReadSequence],
        keeper: usize,
        dupes: &mut Vec<usize>,
    ) -> JResult<()> {
        if dupes.is_empty() {
            hist.duplication.increment(1);
            return Ok(());
        }
        dupes.push(keeper);
        let n = dupes.len() as i32;
        // Picard counts the group even if optical detection throws.
        hist.duplication.increment(n);
        let finder = self.optical_duplicate_finder.ok_or_else(null)?;
        let locs: Vec<&dyn PhysicalLocation> = dupes
            .iter()
            .map(|&i| &rows[i].end as &dyn PhysicalLocation)
            .collect();
        // Java prints the hash code of the object behind the `@`.
        let text =
            || "picard.sam.markduplicates.EstimateLibraryComplexity$PairedReadSequence@".into();
        for flag in finder.findOpticalDuplicates(&locs, Some(&rows[keeper].end), &text)? {
            if flag {
                hist.optical.increment(n);
            }
        }
        Ok(())
    }
    pub(super) fn minLength(&self, a: &[u8], b: &[u8]) -> i32 {
        a.len().min(b.len()).min(self.max_read_length as usize) as i32
    }
}
