//! `java.util.TreeSet` with a comparator that the caller passes to each call.
//!
//! Picard's comparators of read ends subtract integers. Where a difference wraps, the order is
//! not transitive and the result depends on the calls before; `java_behavior` has the model.
use java_behavior::sorted_collections::{JavaComparator, JavaTreeSet};
use std::convert::Infallible;

type Compare<T> = fn(&T, &T) -> i32;

struct Order<T>(Compare<T>);
impl<T> JavaComparator<T> for Order<T> {
    type Error = Infallible;
    fn compare(&mut self, a: &T, b: &T) -> Result<i32, Infallible> {
        Ok(self.0(a, b))
    }
}

/// Pass the same comparator to every call.
pub struct ComparatorTree<T>(JavaTreeSet<T, Order<T>>);

impl<T> Default for ComparatorTree<T> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T> ComparatorTree<T> {
    pub fn new() -> Self {
        Self(JavaTreeSet::new(Order(|_, _| 0)))
    }
    fn ordered(&mut self, compare: Compare<T>) -> &mut JavaTreeSet<T, Order<T>> {
        self.0.comparator_mut().0 = compare;
        &mut self.0
    }
    /// `add`: false, and the set unchanged, if an equal element is there.
    pub fn insert(&mut self, value: T, compare: Compare<T>) -> bool {
        let Ok(added) = self.ordered(compare).add(value);
        added
    }
    pub fn len(&self) -> usize {
        self.0.len()
    }
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }
    pub fn first(&self) -> Option<&T> {
        self.0.first()
    }
    pub fn iter(&self) -> impl DoubleEndedIterator<Item = &T> {
        self.0.iter()
    }
    /// The element that `contains(key)` finds, if any: `ceiling` makes the same comparisons, and
    /// without an equal element it returns one of those which compared unequal.
    pub fn get(&mut self, key: &T, compare: Compare<T>) -> Option<&T> {
        let Ok(found) = self.ordered(compare).ceiling(key);
        found.filter(|found| compare(key, found) == 0)
    }
    pub fn remove(&mut self, key: &T, compare: Compare<T>) -> Option<T> {
        let Ok(removed) = self.ordered(compare).take(key);
        removed
    }
    pub fn poll_first(&mut self) -> Option<T> {
        self.0.poll_first()
    }
}
