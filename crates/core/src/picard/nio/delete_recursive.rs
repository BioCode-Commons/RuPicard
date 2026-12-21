//! Port of `picard/nio/DeleteRecursive.java` (owner: S0C).
//!
//! Keep a shutdown guard in the application scope when using the global
//! registry. Independent owners can instead retain a scoped registry.
#![allow(non_snake_case)]

use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use rupicard_jdk::java::{
    io::file::file_name,
    lang::throwable::{JResult, JavaException},
};
use std::{
    collections::HashSet,
    ffi::OsString,
    path::{Path, PathBuf},
    sync::{LazyLock, Mutex},
};

#[derive(Default)]
struct Entries {
    seen: HashSet<Option<OsString>>,
    stack: Vec<Option<PathBuf>>,
}
type Registry = Mutex<Option<Entries>>;
static GLOBAL: LazyLock<Registry> = LazyLock::new(registry);

fn registry() -> Registry {
    Mutex::new(Some(Entries::default()))
}
fn error(class: &'static str, detail: &str) -> JavaException {
    JavaException {
        class,
        message: Some(detail.into()),
    }
}

fn push(registry: &Registry, path: Option<&Path>) -> JResult<()> {
    let mut guard = registry.lock().unwrap_or_else(|e| e.into_inner());
    let entries = guard
        .as_mut()
        .ok_or_else(|| error("java.lang.IllegalStateException", "Shutdown in progress"))?;
    // UnixPath removes repeated separators but retains internal "." components.
    // std::path::Path equality alone would collapse some distinct registrations.
    let owned = path.map(|p| match p.to_str() {
        Some(text) => PathBuf::from(file_name(text)),
        None => p.to_owned(),
    });
    if entries
        .seen
        .insert(owned.as_ref().map(|p| p.as_os_str().to_owned()))
    {
        entries.stack.push(owned);
    }
    Ok(())
}

fn drain(registry: &Registry, mut remove: impl FnMut(&Path)) -> JResult<()> {
    // Detach the entire set before any filesystem call. Registration during
    // cleanup must observe shutdown without having to wait for file I/O.
    let entries = registry
        .lock()
        .unwrap_or_else(|e| e.into_inner())
        .take()
        .ok_or_else(|| {
            error(
                "java.lang.NullPointerException",
                r#"Cannot invoke "java.util.Collection.toArray()" because "<parameter1>" is null"#,
            )
        })?;
    for item in entries.stack.into_iter().rev() {
        // The original catch block calls path.toString() even for a null path.
        let path = item.ok_or_else(|| {
            error(
                "java.lang.NullPointerException",
                r#"Cannot invoke "java.nio.file.Path.toString()" because "path" is null"#,
            )
        })?;
        remove(&path);
    }
    Ok(())
}

fn remove_tree(path: &Path) {
    // Picard ignores an individual cleanup error and continues in reverse order.
    let _ = IOUtil::recursiveDelete(path);
}

#[must_use = "Keep a guard alive until normal shutdown."]
pub struct DeleteRecursivelyOnExitPathHook {
    local: Option<Registry>,
}

impl DeleteRecursivelyOnExitPathHook {
    fn new() -> Self {
        Self { local: None }
    }
    pub fn add(path: Option<&Path>) -> JResult<()> {
        push(&GLOBAL, path)
    }
    pub fn runHooks() -> JResult<()> {
        drain(&GLOBAL, remove_tree)
    }

    pub fn shutdownGuard() -> Self {
        Self::new()
    }
    pub fn scoped() -> Self {
        Self {
            local: Some(registry()),
        }
    }
    fn entries(&self) -> &Registry {
        self.local.as_ref().unwrap_or(&GLOBAL)
    }
    pub fn register(&self, path: Option<&Path>) -> JResult<()> {
        push(self.entries(), path)
    }
    pub fn finish(&self) -> JResult<()> {
        drain(self.entries(), remove_tree)
    }
    pub fn pending(&self) -> Option<Vec<Option<PathBuf>>> {
        self.entries()
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .as_ref()
            .map(|x| x.stack.clone())
    }
}
impl Drop for DeleteRecursivelyOnExitPathHook {
    fn drop(&mut self) {
        let _ = self.finish();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lifo_and_reentrant_registration() {
        let r = registry();
        for name in ["a", "b/c", "a", "b/./c", "b//c/"] {
            push(&r, Some(Path::new(name))).unwrap();
        }
        let mut history = vec![];
        drain(&r, |p| {
            history.push(p.as_os_str().to_owned());
            assert_eq!(
                push(&r, None).unwrap_err().class,
                "java.lang.IllegalStateException"
            );
        })
        .unwrap();
        assert_eq!(history, ["b/./c", "b/c", "a"]);
        assert_eq!(
            drain(&r, |_| unreachable!()).unwrap_err().class,
            "java.lang.NullPointerException"
        );
    }

    #[test]
    fn null_aborts_remaining_entries() {
        let r = registry();
        push(&r, Some(Path::new("first"))).unwrap();
        push(&r, None).unwrap();
        push(&r, Some(Path::new("last"))).unwrap();
        let mut history = vec![];
        let err = drain(&r, |p| history.push(p.to_owned())).unwrap_err();
        assert_eq!(history, vec![PathBuf::from("last")]);
        assert_eq!(err.class, "java.lang.NullPointerException");
        assert_eq!(
            push(&r, None).unwrap_err().message.unwrap(),
            "Shutdown in progress"
        );
    }

    #[test]
    fn concurrent_registration_only_adds_once() {
        let r = registry();
        std::thread::scope(|scope| {
            for _ in 0..6 {
                scope.spawn(|| {
                    for _ in 0..500 {
                        push(&r, Some(Path::new("same"))).unwrap();
                    }
                });
            }
        });
        let mut n = 0;
        drain(&r, |_| n += 1).unwrap();
        assert_eq!(n, 1);
    }
}
