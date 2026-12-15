//! Port of `picard/nio/PathProvider.java` (owner: S0C). The enum's
//! constructor configures Google's NIO provider, a third-party library in the
//! JVM: Java initializes the stock enum where stock does (the banner), and
//! Rust reads the result.

use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime;

/// One constant: its `toString()` and `isAvailable`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PathProvider {
    /// `toString()`.
    pub name: JavaString,
    /// `isAvailable`.
    pub is_available: bool,
}

/// `values()`, in order.
pub fn values<T: Transport>(ch: &mut Channel<T>) -> Result<Vec<PathProvider>, Fault> {
    Ok(runtime::path_providers(ch)?
        .into_iter()
        .map(|(name, is_available)| PathProvider { name, is_available })
        .collect())
}
