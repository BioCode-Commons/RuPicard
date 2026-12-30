//! Port of `picard/nio/PicardIOUtils.java` (owner: S0C).
//!
//! Retain one owner through normal application shutdown. Recursive directory
//! cleanup and plain file/index cleanup have separate registries.
#![allow(non_snake_case)]

use super::delete_recursive::DeleteRecursivelyOnExitPathHook;
use ruhtsjdk::htsjdk::samtools::util::{FileExtensions, IOUtil, nio::DeleteOnExitPathHook};
use rupicard_jdk::java::{
    io::file::{absolute, create_temp_file, file_name},
    lang::{
        j_str::JStr,
        throwable::{JavaException, ThrowableRef},
    },
    util::regex::pattern::Pattern,
};
use std::{
    path::{Path, PathBuf},
    sync::Arc,
};

fn message(class: &'static str, detail: &str) -> ThrowableRef {
    ThrowableRef::message(class, Some(Arc::new(JStr::from(detail))))
}
fn throwable(error: JavaException) -> ThrowableRef {
    ThrowableRef::message(error.class, error.message.map(Arc::new))
}

#[must_use = "Retain this owner for the lifetime of the temporary files."]
pub struct PicardIOUtils {
    recursive: DeleteRecursivelyOnExitPathHook,
    files: DeleteOnExitPathHook,
}

impl Default for PicardIOUtils {
    fn default() -> Self {
        Self::new()
    }
}
impl PicardIOUtils {
    pub fn new() -> Self {
        Self {
            recursive: DeleteRecursivelyOnExitPathHook::scoped(),
            files: DeleteOnExitPathHook::scoped(),
        }
    }

    pub fn deleteOnExit(&self, path: Option<&Path>) -> Result<(), ThrowableRef> {
        self.recursive.register(path).map_err(throwable)
    }
    pub fn createTempFile(
        &self,
        name: Option<&str>,
        extension: Option<&str>,
    ) -> Result<PathBuf, ThrowableRef> {
        self.createTempFileInDirectory(name, extension, None)
    }
    pub fn createTempFileInDirectory(
        &self,
        name: Option<&str>,
        extension: Option<&str>,
        targetDir: Option<&Path>,
    ) -> Result<PathBuf, ThrowableRef> {
        let path = create_temp_file(name, extension, targetDir).map_err(|error| {
            if error.class != "java.io.IOException" {
                return throwable(error);
            }
            let mut detail = JStr::from("Cannot create temp file: ");
            if let Some(msg) = error.message.as_ref() {
                detail.push_jstr(msg);
            } else {
                detail.push_str("null");
            }
            ThrowableRef::with_cause(
                "picard.PicardException",
                Some(Arc::new(detail)),
                Some(throwable(error)),
            )
        })?;
        let register = |p: &Path| {
            self.files
                .register(p)
                .map_err(|s| message("java.lang.IllegalStateException", s))
        };
        register(&path)?;
        let base = absolute(&path).map_err(|e| message("java.io.IOException", &e.to_string()))?;
        for suffix in [
            FileExtensions::TRIBBLE_INDEX,
            FileExtensions::TABIX_INDEX,
            FileExtensions::BAI_INDEX,
        ] {
            register(Path::new(&format!("{base}{suffix}")))?;
        }
        // replaceAll deliberately treats the extension as an unescaped
        // expression. A bad pattern fails after the first four registrations.
        let expression = format!("{}$", extension.unwrap_or("null"));
        let alternate = Pattern::compile(&expression)
            .and_then(|p| p.replace_all_literal(&base, FileExtensions::BAI_INDEX))
            .map_err(throwable)?;
        register(Path::new(&file_name(&alternate)))?;
        register(Path::new(&format!("{base}.md5")))?;
        Ok(path)
    }
    pub fn deleteRecursively(path: Option<&Path>) -> Result<(), ThrowableRef> {
        let path=path.ok_or_else(||message("java.lang.NullPointerException",
            r#"Cannot invoke "java.nio.file.Path.getFileSystem()" because "<parameter1>" is null"#))?;
        IOUtil::recursiveDelete(path).map_err(|error| {
            let detail = error.getMessage();
            let cause = error.getCause().map(|_| {
                for class in [
                    "java.nio.file.NoSuchFileException",
                    "java.nio.file.AccessDeniedException",
                    "java.nio.file.DirectoryNotEmptyException",
                    "java.nio.file.FileSystemException",
                    "java.io.IOException",
                ] {
                    if let Some(text) = detail
                        .strip_prefix(class)
                        .and_then(|s| s.strip_prefix(": "))
                    {
                        return message(class, text);
                    }
                }
                message("java.io.IOException", detail)
            });
            ThrowableRef::with_cause(error.className(), Some(Arc::new(JStr::from(detail))), cause)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn null_path() {
        assert_eq!(
            PicardIOUtils::deleteRecursively(None).unwrap_err().class(),
            "java.lang.NullPointerException"
        );
    }
    #[test]
    fn prefix_length_is_in_utf16_units() {
        let runtime = PicardIOUtils::new();
        assert_eq!(
            runtime.createTempFile(None, None).unwrap_err().class(),
            "java.lang.NullPointerException"
        );
        assert_eq!(
            runtime
                .createTempFile(Some("💎"), None)
                .unwrap_err()
                .class(),
            "java.lang.IllegalArgumentException"
        );
    }
}
