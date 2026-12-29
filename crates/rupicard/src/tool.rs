//! The type of a registry entry. The entries are generated (`registry.rs`).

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
}

/// Looks a tool up by name.
pub fn find(tools: &'static [Tool], name: &str) -> Option<&'static Tool> {
    tools.iter().find(|t| t.name == name)
}
