//! Port of `picard/util/Iterators.java` (owner: U-BASE).

use super::atomic_iterator::AtomicIterator;
use std::sync::{Mutex, PoisonError};

/// The Iterable overload acquires the iterator at construction, exactly once.
pub fn atomic_iterator_of<E, F, I>(backing: I) -> impl AtomicIterator<E, F>
where
    I: IntoIterator<Item = Result<Option<E>, F>>,
{
    atomic_iterator_of_iterator(backing.into_iter())
}

/// The Iterator overload shares the source. A native Iterator::next combines
/// Java hasNext and next, so its entire call belongs under the same lock.
pub fn atomic_iterator_of_iterator<E, F, I>(backing: I) -> impl AtomicIterator<E, F>
where
    I: Iterator<Item = Result<Option<E>, F>>,
{
    Monitor(Mutex::new(backing))
}

struct Monitor<I>(Mutex<I>);

impl<E, F, I: Iterator<Item = Result<Option<E>, F>>> AtomicIterator<E, F> for Monitor<I> {
    fn next(&self) -> Result<Option<E>, F> {
        // Java releases its monitor even on failure. Ask the source again on
        // every call, including after an error, a null element or exhaustion.
        let mut backing = self.0.lock().unwrap_or_else(PoisonError::into_inner);
        backing.next().unwrap_or(Ok(None))
    }
}
