//! Port of `picard/sam/markduplicates/ElcDuplicatesFinder.java` (owner: T16).

use super::util::optical_duplicate_finder::Finder;
use super::util::read_ends_for_mark_duplicates::End;
use ruhtsjdk::htsjdk::samtools::util::Histogram;
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use std::collections::BTreeMap;

#[derive(Default)]
pub(super) struct Groups {
    // Duplicate groups and optical duplicates, by number of pairs.
    bins: BTreeMap<i32, (i64, i64)>,
}

impl Groups {
    pub fn fill<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        caps: &Caps,
        finder: &Finder,
        first: End,
        mut duplicates: Vec<End>,
    ) -> Result<(), Fault> {
        let size = (duplicates.len() + 1) as i32;
        let counts = self.bins.entry(size).or_default();
        counts.0 += 1;
        if !duplicates.is_empty() {
            // Picard adds the keeper at the end of the list.
            let keeper = duplicates.len();
            duplicates.push(first);
            let optical = finder.find(ch, caps, &duplicates, keeper)?;
            counts.1 += optical.iter().filter(|&&x| x).count() as i64;
        }
        Ok(())
    }

    pub fn summarize(self, minimum: i32) -> (Histogram<i32>, i64, i64, i64) {
        let (mut total, mut duplicates, mut optical) = (0, 0, 0);
        let mut hist = Histogram::new();
        for (n, (count, found)) in self.bins {
            hist.incrementBy(n, count as f64);
            if count >= i64::from(minimum) {
                total += i64::from(n) * count;
                duplicates += i64::from(n - 1) * count;
                optical += found;
            }
        }
        (hist, total, duplicates, optical)
    }
}
