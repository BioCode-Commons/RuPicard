//! Port of `picard/util/AtomicIterator.java` (owner: U-BASE).

/// Shares one source between consumers. Each call performs one atomic
/// availability check and, if available, retrieves one element.
pub trait AtomicIterator<T, F> {
    /// Java Optional.empty() represents either a null item or exhaustion.
    /// An error is a failure of this call and does not terminate the source.
    fn next(&self) -> Result<Option<T>, F>;
}
