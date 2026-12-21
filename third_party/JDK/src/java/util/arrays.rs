//! `java.util.Arrays`.

use super::tree_map::{Comparator, NaturalDouble};

/// `sort(double[])`: the order of `Double.compareTo`. The Javadoc doesn't say where NaNs with
/// different bits go; Java 17 leaves them in their order (B4jGen, doubles_sort.tsv), so the sort is
/// stable. Other doubles that compare equal have the same bits.
pub fn sort_f64(a: &mut [f64]) {
    a.sort_by(NaturalDouble::compare);
}
