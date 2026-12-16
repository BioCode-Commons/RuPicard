//! Port of `picard/util/Iterators.java` (owner: U-BASE).

use super::atomic_iterator::AtomicIterator;
use std::sync::{Mutex, PoisonError};

/// Both `atomicIteratorOf` methods: an `Iterable` and an `Iterator`.
///
/// An element is what `next()` gives: `Ok(None)` is a null, which the result cannot tell from the
/// end, as in Java; `Err` is an exception of `hasNext()` or `next()`, after which the iterator can
/// still be used. Each call asks the source again, also after the end.
pub fn atomic_iterator_of<E, F, I>(backing: I) -> impl AtomicIterator<E, F>
where
    I: IntoIterator<Item = Result<Option<E>, F>>,
{
    Monitor(Mutex::new(backing.into_iter()))
}

struct Monitor<I>(Mutex<I>);

impl<E, F, I: Iterator<Item = Result<Option<E>, F>>> AtomicIterator<E, F> for Monitor<I> {
    fn next(&self) -> Result<Option<E>, F> {
        // Java's monitor is released when a thread fails inside it, so poisoning is ignored
        let mut backing = self.0.lock().unwrap_or_else(PoisonError::into_inner);
        backing.next().unwrap_or(Ok(None))
    }
}
