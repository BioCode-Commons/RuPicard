//! Port of `picard/util/AtomicIterator.java` (owner: U-BASE).

/// An iterator that several threads can share. `F` is what the source of the elements throws.
pub trait AtomicIterator<T, F> {
    /// The next element, or `None` if there is no more.
    fn next(&self) -> Result<Option<T>, F>;
}
