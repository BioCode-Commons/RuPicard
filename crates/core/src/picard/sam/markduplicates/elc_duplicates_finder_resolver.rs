//! Port of `picard/sam/markduplicates/ElcDuplicatesFinderResolver.java` (owner: T16).
#![allow(non_snake_case)]
use super::elc_duplicates_finder::{DuplicateSearch, Groups};
use super::elc_hash_based_duplicates_finder::ElcHashBasedDuplicatesFinder;
use super::elc_identical_bases_duplicates_finder::ElcIdenticalBasesDuplicatesFinder;
use super::estimate_library_complexity::PairedReadSequence;
use super::util::optical_duplicate_finder::OpticalDuplicateFinder;
use rupicard_jdk::java::lang::throwable::JResult;

pub struct ElcDuplicatesFinderResolver<'a> {
    use_barcodes: bool,
    pub hash_based_duplicates_finder: ElcHashBasedDuplicatesFinder<'a>,
    identical_bases_duplicate_finder: ElcIdenticalBasesDuplicatesFinder<'a>,
}
impl<'a> ElcDuplicatesFinderResolver<'a> {
    const BOUNDARY_LIBRARY_SIZE: usize = 100;
    pub fn new(
        rate: f64,
        limit: i32,
        prefix: i32,
        use_barcodes: bool,
        finder: Option<&'a OpticalDuplicateFinder>,
    ) -> Self {
        Self {
            use_barcodes,
            hash_based_duplicates_finder: ElcHashBasedDuplicatesFinder::new(
                rate, limit, prefix, finder,
            ),
            identical_bases_duplicate_finder: ElcIdenticalBasesDuplicatesFinder::new(
                rate,
                limit,
                prefix,
                use_barcodes,
                finder,
            ),
        }
    }
    pub fn resolveAndSearch(
        &mut self,
        rows: &mut [PairedReadSequence],
        slots: &mut [Option<usize>],
        hist: &mut Groups,
    ) -> JResult<()> {
        if self.use_barcodes || slots.len() < Self::BOUNDARY_LIBRARY_SIZE {
            self.identical_bases_duplicate_finder
                .searchDuplicates(rows, slots, hist)
        } else {
            self.hash_based_duplicates_finder
                .searchDuplicates(rows, slots, hist)
        }
    }
}
