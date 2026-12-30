//! Port of `picard/cmdline/argumentcollections/ReferenceArgumentCollection.java`
//! (owner: S0C).

use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::arguments::{self, Handle, Target};
use rupicard_spi::runtime::{self, Level};

use super::{
    optional_reference_argument_collection as optional,
    required_reference_argument_collection as required,
};
use crate::picard::nio::picard_bucket_utils::FILE_SCHEME;
use crate::picard::nio::picard_hts_path::PicardHtsPath;

/// The interface's default `getHtsPath()`, for a collection that defines only
/// `getReferenceFile()`: the path of the file's URI, or null.
pub fn default_hts_path<T: Transport>(
    ch: &mut Channel<T>,
    reference_file: Option<&JavaString>,
) -> Result<Option<PicardHtsPath>, Fault> {
    match reference_file {
        None => Ok(None),
        Some(f) => Ok(Some(PicardHtsPath::from_file(ch, f)?)),
    }
}

/// `getHtsPath()` of one of the two stock collections, read from the parsed
/// object: its `REFERENCE_SEQUENCE`. A tool with a collection class of its
/// own ports that class's method instead.
pub fn hts_path<T: Transport>(
    ch: &mut Channel<T>,
    collection: Handle,
    class: &JavaString,
) -> Result<Option<PicardHtsPath>, Fault> {
    let declaring = [optional::CLASS, required::CLASS]
        .into_iter()
        .find(|c| class.eq_str(c))
        .ok_or_else(|| {
            Fault::Internal(format!(
                "the reference argument collection {class} needs the port of its tool"
            ))
        })?;
    let v = arguments::field_get(
        ch,
        Target::Object(collection),
        declaring,
        "REFERENCE_SEQUENCE",
    )?;
    match v {
        Value::Null => Ok(None),
        Value::HtsPath { raw, .. } => Ok(Some(PicardHtsPath::new(raw))),
        v => Err(Fault::Internal(format!("REFERENCE_SEQUENCE is {v:?}"))),
    }
}

/// `getFileSafe(picardPath, log)`: the path of a File for any reference. A
/// reference that is not on a local file system gets a warning (from the
/// `Log` of `log_class`) and a placeholder File over its raw string.
pub fn get_file_safe<T: Transport>(
    ch: &mut Channel<T>,
    path: Option<&PicardHtsPath>,
    log_class: &str,
) -> Result<Option<JavaString>, Fault> {
    let Some(path) = path else {
        return Ok(None);
    };
    let scheme = path
        .scheme(ch)?
        .ok_or_else(|| Fault::Internal("HtsPath.getScheme() is null".to_string()))?;
    if scheme.eq_str(FILE_SCHEME) {
        return Ok(Some(path.to_file(ch)?));
    }
    let message = runtime::format(
        ch,
        "The reference specified by %s cannot be used as a local file object",
        &[Value::Str(path.raw_input_string().clone())],
    )?;
    runtime::log(ch, log_class, Level::Warning, None, &[Value::Str(message)])?;
    // new File(raw), by its (normalized) path
    Ok(Some(runtime::file_path(ch, path.raw_input_string())?))
}

pub use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use ruhtsjdk::htsjdk::samtools::util::{IOUtil, Log};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    path::{Path, PathBuf},
    rc::Rc,
};

fn error(class: &'static str, message: &str) -> JavaException {
    JavaException {
        class,
        message: Some(message.into()),
    }
}

fn missing(message: &str) -> JavaException {
    error("java.lang.NullPointerException", message)
}

/// The argument stores its original path object. Reading an existing reference
/// must not reparse the string or replace a shared object with a fresh copy.
pub fn new_path(raw: Option<&str>) -> JResult<Rc<HtsPath>> {
    HtsPath::fromNullable(raw)
        .map(Rc::new)
        .map_err(|e| error(e.className(), e.getMessage()))
}

use rupicard_jdk::java::io::file::{absolute as absolute_file, file_name, file_uri};

pub(super) fn absolute(file: &Path) -> JResult<String> {
    absolute_file(file).map_err(|e| error("java.io.IOException", &e.to_string()))
}

fn from_file(file: &Path) -> JResult<Rc<HtsPath>> {
    let uri = file_uri(file).map_err(|e| error("java.io.IOException", &e.to_string()))?;
    new_path(Some(&uri))
}

/// Keep the provider identity with the path. A GCS object name must never be
/// passed to the operating system as a local filename.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ReferencePath {
    Local(PathBuf),
    Gcs { bucket: String, path: String },
}

impl ReferencePath {
    pub fn display(&self) -> &Self {
        self
    }
}

impl std::fmt::Display for ReferencePath {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Local(p) => p.display().fmt(f),
            Self::Gcs { path, .. } => f.write_str(path),
        }
    }
}

fn local_path(path: &HtsPath) -> JResult<PathBuf> {
    IOUtil::getPath(path.getURIString()).map_err(|e| {
        if e.className() == "java.io.IOException" {
            error(
                "htsjdk.samtools.util.RuntimeIOException",
                &format!("{}: {}", e.className(), e.getMessage()),
            )
        } else {
            error(e.className(), e.getMessage())
        }
    })
}

/// PicardHtsPath resolves its URI via IOUtil, including originally relative
/// inputs whose cached HtsPath.toPath() would still be relative.
pub(super) fn reference_path(path: &HtsPath) -> JResult<ReferencePath> {
    let uri = path.getURIString();
    if path.getScheme().eq_ignore_ascii_case("gs") {
        let (bucket, path) = rupicard_gcs_nio::path::components(uri, path.getURIPath())
            .map_err(|message| error("java.lang.IllegalArgumentException", &message))?;
        return Ok(ReferencePath::Gcs { bucket, path });
    }
    let mut local = local_path(path)?;
    // Java 17 UnixUriUtils removes one literal trailing slash before
    // decoding file:/// paths. RuHTSJDK 8ff85f6 drops every trailing slash
    // after decoding. File.getPath() still omits the separator in either case.
    if uri.starts_with("file:///") && !local.as_os_str().as_encoded_bytes().ends_with(b"/") {
        let raw = uri.strip_suffix('/').unwrap_or(uri);
        if raw.ends_with('/') || raw.ends_with("%2f") || raw.ends_with("%2F") {
            local.push("");
        }
    }
    Ok(ReferencePath::Local(local))
}

#[allow(non_snake_case)]
pub trait ReferenceArgumentCollection {
    fn getReferenceFile(&self) -> JResult<Option<PathBuf>>;

    fn getReferencePath(&self) -> JResult<Option<ReferencePath>> {
        if self.getHtsPath()?.is_none() {
            return Ok(None);
        }
        let path=self.getHtsPath()?.ok_or_else(||missing(r#"Cannot invoke "picard.nio.PicardHtsPath.toPath()" because the return value of "picard.cmdline.argumentcollections.ReferenceArgumentCollection.getHtsPath()" is null"#))?;
        reference_path(&path).map(Some)
    }

    fn getHtsPath(&self) -> JResult<Option<Rc<HtsPath>>> {
        if self.getReferenceFile()?.is_none() {
            return Ok(None);
        }
        let file = self.getReferenceFile()?.ok_or_else(|| {
            missing(r#"Cannot invoke "java.io.File.toURI()" because "file" is null"#)
        })?;
        from_file(&file).map(Some)
    }

    fn getFileSafe(path: Option<&HtsPath>, log: Option<&str>) -> JResult<Option<PathBuf>>
    where
        Self: Sized,
    {
        let Some(path) = path else {
            return Ok(None);
        };
        if path.getScheme() == FILE_SCHEME {
            // UnixPath.toFile constructs a File from the decoded path string.
            // File normalizes trailing separators even when Path retains one.
            let local = local_path(path)?;
            return Ok(Some(PathBuf::from(file_name(&local.to_string_lossy()))));
        }
        let log = log.ok_or_else(|| {
            missing(
                r#"Cannot invoke "htsjdk.samtools.util.Log.warn(Object[])" because "log" is null"#,
            )
        })?;
        let raw = path.getRawInputString();
        Log::getInstance(log).warn([format!(
            "The reference specified by {raw} cannot be used as a local file object"
        )]);
        Ok(Some(PathBuf::from(file_name(raw))))
    }
}

#[cfg(test)]
mod tests {
    use super::super::optional_reference_argument_collection::OptionalReferenceArgumentCollection as Optional;
    use super::super::required_reference_argument_collection::RequiredReferenceArgumentCollection as Required;
    use super::*;
    use std::cell::Cell;

    struct Legacy(Cell<usize>);
    impl ReferenceArgumentCollection for Legacy {
        fn getReferenceFile(&self) -> JResult<Option<PathBuf>> {
            let remaining = self.0.get();
            self.0.set(remaining.saturating_sub(1));
            Ok((remaining > 0).then(|| PathBuf::from("x #a/./β.fa")))
        }
    }

    #[test]
    fn default_getters_repeat_the_original_calls() {
        let legacy = Legacy(Cell::new(4));
        let p = legacy.getReferencePath().unwrap().unwrap();
        assert!(p.to_string().ends_with("/x #a/./β.fa"));
        assert_eq!(legacy.0.get(), 0);
        assert!(legacy.getReferencePath().unwrap().is_none());
        let unstable = Legacy(Cell::new(1));
        assert_eq!(
            unstable.getHtsPath().unwrap_err().class,
            "java.lang.NullPointerException"
        );
        let later = Legacy(Cell::new(2));
        assert_eq!(
            later.getReferencePath().unwrap_err().class,
            "java.lang.NullPointerException"
        );
    }

    #[test]
    fn configured_reference_defaults_use_absolute_raw_paths() {
        assert!(Optional::default().getHtsPath().unwrap().is_none());
        let optional = Optional::with_default(Some(Path::new("a//b #1.fa"))).unwrap();
        let path = optional.getHtsPath().unwrap().unwrap();
        assert!(path.getRawInputString().ends_with("/a/b #1.fa"));
        assert!(path.getURIString().ends_with("/a/b%20%231.fa"));
        assert!(Rc::ptr_eq(&path, &optional.getHtsPath().unwrap().unwrap()));
        assert!(Required::default().getReferenceFile().unwrap().is_none());
    }

    #[test]
    fn path_spelling_preserves_encoded_trailing_separator_only_for_lowercase_file_uri() {
        for (source, want) in [
            ("file:///tmp/x%2F", "/tmp/x/"),
            ("file:///tmp/x//", "/tmp/x/"),
            ("file:/tmp/x%2F", "/tmp/x"),
            ("FILE:///tmp/x%2F", "/tmp/x"),
            ("file:///tmp/x/", "/tmp/x"),
        ] {
            let path = new_path(Some(source)).unwrap();
            assert_eq!(reference_path(&path).unwrap().to_string(), want);
        }
        let required = Required {
            REFERENCE_SEQUENCE: Some(new_path(Some("file:///tmp/x%2F")).unwrap()),
        };
        assert_eq!(
            required
                .getReferenceFile()
                .unwrap()
                .unwrap()
                .display()
                .to_string(),
            "/tmp/x"
        );
    }

    #[test]
    fn cloud_paths_retain_the_bucket_and_object_key() {
        let path = new_path(Some("gs://test-bucket/abc%20def//x")).unwrap();
        assert_eq!(
            reference_path(&path).unwrap(),
            ReferencePath::Gcs {
                bucket: "test-bucket".into(),
                path: "/abc def//x".into()
            }
        );
        assert_eq!(
            Required::getFileSafe(Some(&path), None).unwrap_err().class,
            "java.lang.NullPointerException"
        );
        assert!(Required::getFileSafe(None, None).unwrap().is_none());
    }
}
