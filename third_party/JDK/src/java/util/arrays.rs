//! `java.util.Arrays`.

use super::tree_map::{Comparator, NaturalDouble};
use crate::java::lang::throwable::{JResult, JavaException};
use java_behavior::object_sort::{self, SortFailure};

/// `sort(double[])`: the order of `Double.compareTo`. The Javadoc doesn't say where NaNs with
/// different bits go; Java 17 leaves them in their order (B4jGen, doubles_sort.tsv), so the sort is
/// stable. Other doubles that compare equal have the same bits.
pub fn sort_f64(a: &mut [f64]) {
    a.sort_by(NaturalDouble::compare);
}

/// `sort(T[], Comparator)`, and so `Collections.sort` and `List.sort`, for a comparator that may
/// throw or break its contract; the model is `java_behavior::object_sort`. After a failure of
/// the comparator `items` holds what the array holds in Java: some elements can be there twice
/// and others be missing. For an ordering that keeps the contract, any stable sort does the same.
pub fn sort_by<T: Clone>(
    items: &mut [T],
    compare: impl FnMut(&T, &T) -> JResult<i32>,
) -> JResult<()> {
    object_sort::sort_by(items, compare).map_err(|failure| match failure {
        SortFailure::Comparison(error) => error,
        SortFailure::IllegalArgument(message) => JavaException {
            class: "java.lang.IllegalArgumentException",
            message: Some(message.into()),
        },
    })
}
