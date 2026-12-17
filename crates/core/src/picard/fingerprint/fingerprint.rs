//! Port of `picard/fingerprint/Fingerprint.java` (owner: U-FP).

use super::{haplotype_probabilities::Likelihood, snp::Snp};
use std::collections::BTreeMap;

// Fingerprint is a TreeMap. Block starts are unique since the map
// rejects duplicate loci. String.compareTo compares UTF-16 units.
pub(super) type BlockKey = (Vec<u16>, i32);
pub(super) type Fingerprint<'a> = BTreeMap<BlockKey, Call<'a>>;

#[derive(Clone, Copy)]
pub(super) struct Call<'a> {
    pub snp: &'a Snp,
    pub maf: f64,
    pub likelihood: Likelihood,
    pub counts: [i32; 2],
}
