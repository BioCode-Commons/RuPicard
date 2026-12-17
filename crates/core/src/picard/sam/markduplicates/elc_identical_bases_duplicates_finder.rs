//! Port of `picard/sam/markduplicates/ElcIdenticalBasesDuplicatesFinder.java` (owner: T16).

use super::elc_duplicates_finder::Groups;
use super::estimate_library_complexity::Pair;
use super::util::optical_duplicate_finder::Finder;
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};

pub(super) struct Search {
    pub prefix: usize,
    pub rate: f64,
    pub finder: Finder,
}

impl Search {
    fn matches(&self, a: &Pair, b: &Pair) -> bool {
        if a.end.barcode != b.end.barcode {
            return false;
        }
        let size = |i: usize| a.bases[i].len().min(b.bases[i].len());
        let allowed = ((size(0) + size(1)) as f64 * self.rate).floor() as usize;
        let mut diff = 0;
        for i in 0..2 {
            for k in self.prefix..size(i) {
                if a.bases[i][k] != b.bases[i][k] {
                    diff += 1;
                    if diff > allowed {
                        return false;
                    }
                }
            }
        }
        true
    }

    // The command's rule requires BARCODE_TAG. ElcDuplicatesFinderResolver
    // therefore selects this finder at every library size.
    pub fn search<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        caps: &Caps,
        list: &[Pair],
        groups: &mut Groups,
    ) -> Result<(), Fault> {
        let mut taken = vec![false; list.len()];
        for (i, a) in list.iter().enumerate() {
            if taken[i] {
                continue;
            }
            let mut duplicates = Vec::new();
            for j in i + 1..list.len() {
                if !taken[j] && self.matches(a, &list[j]) {
                    taken[j] = true;
                    duplicates.push(list[j].end);
                }
            }
            groups.fill(ch, caps, &self.finder, a.end, duplicates)?;
        }
        Ok(())
    }
}
