//! Build-time source paths shared by native metadata readers.
//! This module has no Java runtime or artifact configuration.

use std::path::{Path, PathBuf};

/// Root of the checkout this crate was built from, never an environment override.
pub fn checkout_root() -> PathBuf {
    // CARGO_MANIFEST_DIR is <root>/crates/rupicard.
    let manifest_dir = Path::new(env!("CARGO_MANIFEST_DIR"));
    manifest_dir
        .parent()
        .and_then(Path::parent)
        .map(Path::to_path_buf)
        .unwrap_or_else(|| manifest_dir.to_path_buf())
}
