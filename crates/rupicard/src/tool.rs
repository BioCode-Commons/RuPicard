//! Registry entry types. The entries themselves are generated (`registry.rs`).

/// How a tool is executed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Route {
    /// Run stock Picard in the pinned JVM.
    Stock,
}

impl Route {
    /// Name used in routing files and provenance records.
    pub fn as_str(self) -> &'static str {
        match self {
            Route::Stock => "stock",
        }
    }
}

/// One Picard command.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Tool {
    /// Command name as typed on the command line.
    pub name: &'static str,
    /// Java source path under `picard/`.
    pub java_path: &'static str,
    /// Picard program group.
    pub group: &'static str,
    /// Owning package id.
    pub package: &'static str,
    /// Route of the tool.
    pub route: Route,
}

/// Looks a tool up by name.
pub fn find(tools: &'static [Tool], name: &str) -> Option<&'static Tool> {
    tools.iter().find(|t| t.name == name)
}

/// The module tree mirroring `picard/**`, re-exported for callers of the registry.
pub use rupicard_core as core_crate;
