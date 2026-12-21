//! Port of picard/nio/PicardBucketUtils.java (owner: S0C).
//!
//! Retain a scoped owner through application shutdown. URI and provider metadata
//! require no storage client. Supply a GCS cleanup callback to delete objects.
#![allow(non_snake_case)]

use super::{
    gatk_utils::GATKUtils,
    picard_hts_path::{PicardHtsPath, ResolvedPath},
    picard_io_utils::PicardIOUtils,
};
use ruhtsjdk::htsjdk::{io::IOPath, samtools::util::FileExtensions};
use rupicard_boundary::wire::JavaString;
use rupicard_jdk::java::{
    io::file::file_name,
    lang::{
        j_str::JStr,
        throwable::{JavaException, ThrowableRef},
    },
};
use std::{collections::HashSet, ffi::OsString, fs::File, io::Read, path::Path, sync::Arc};

/// `GOOGLE_CLOUD_STORAGE_FILESYSTEM_SCHEME`.
pub const GOOGLE_CLOUD_STORAGE_FILESYSTEM_SCHEME: &str = "gs";
/// `HTTP_FILESYSTEM_PROVIDER_SCHEME`.
pub const HTTP_FILESYSTEM_PROVIDER_SCHEME: &str = "http";
/// `HTTPS_FILESYSTEM_PROVIDER_SCHEME`.
pub const HTTPS_FILESYSTEM_PROVIDER_SCHEME: &str = "https";
/// `HDFS_SCHEME`.
pub const HDFS_SCHEME: &str = "hdfs";
/// `FILE_SCHEME`.
pub const FILE_SCHEME: &str = "file";

/// `isGcsUrl(pathSpec)`, from the path's scheme.
pub fn is_gcs_url(scheme: &JavaString) -> bool {
    scheme.eq_str(GOOGLE_CLOUD_STORAGE_FILESYSTEM_SCHEME)
}

/// `isEligibleForPrefetching(...)`, from the path's scheme (None for null).
pub fn is_eligible_for_prefetching(scheme: Option<&JavaString>) -> bool {
    scheme.is_some_and(|s| {
        s.eq_str(GOOGLE_CLOUD_STORAGE_FILESYSTEM_SCHEME)
            || s.eq_str(HTTP_FILESYSTEM_PROVIDER_SCHEME)
            || s.eq_str(HTTPS_FILESYSTEM_PROVIDER_SCHEME)
    })
}

pub const GCLOUD_PICARD_STAGING_DIRECTORY: &str = "gs://hellbender-test-logs/staging/picard/";

type Result<T> = std::result::Result<T, ThrowableRef>;
type Cleanup = Box<dyn FnMut(&str, &str) -> Result<()>>;

fn error(class: &'static str, detail: &str) -> ThrowableRef {
    ThrowableRef::message(class, Some(Arc::new(JStr::from(detail))))
}
fn throwable(exc: JavaException) -> ThrowableRef {
    ThrowableRef::message(exc.class, exc.message.map(Arc::new))
}
fn invalid(detail: &str) -> ThrowableRef {
    error("java.lang.IllegalArgumentException", detail)
}
fn null(detail: &str) -> ThrowableRef {
    error("java.lang.NullPointerException", detail)
}

fn uuid() -> Result<String> {
    let mut data = [0u8; 16];
    File::open("/dev/urandom")
        .and_then(|mut f| f.read_exact(&mut data))
        .map_err(|e| error("java.security.ProviderException", &e.to_string()))?;
    data[6] = data[6] & 0x0f | 0x40;
    data[8] = data[8] & 0x3f | 0x80;
    let raw = format!("{:032x}", u128::from_be_bytes(data));
    Ok(format!(
        "{}-{}-{}-{}-{}",
        &raw[..8],
        &raw[8..12],
        &raw[12..16],
        &raw[16..20],
        &raw[20..]
    ))
}

#[derive(Default)]
struct Registrations {
    seen: HashSet<(Option<String>, OsString)>,
    paths: Vec<ResolvedPath>,
}

#[must_use = "Keep this owner alive until normal shutdown."]
pub struct PicardBucketUtils {
    io: PicardIOUtils,
    registrations: Option<Registrations>,
    cleanup: Option<Cleanup>,
}
impl Default for PicardBucketUtils {
    fn default() -> Self {
        Self::new()
    }
}
impl Drop for PicardBucketUtils {
    fn drop(&mut self) {
        if self.registrations.is_some() {
            let _ = self.drain();
        }
    }
}
impl PicardBucketUtils {
    pub fn new() -> Self {
        Self {
            io: PicardIOUtils::new(),
            registrations: Some(Registrations::default()),
            cleanup: None,
        }
    }

    /// The callback receives the bucket and provider path separately. No local
    /// filesystem operation is issued for an object, including on hook failure.
    pub fn with_remote_cleanup(cleanup: impl FnMut(&str, &str) -> Result<()> + 'static) -> Self {
        let mut owner = Self::new();
        owner.cleanup = Some(Box::new(cleanup));
        owner
    }
    pub fn pending(&self) -> &[ResolvedPath] {
        self.registrations
            .as_ref()
            .map_or(&[], |r| r.paths.as_slice())
    }
    fn register(&mut self, path: ResolvedPath) -> Result<()> {
        let r = self
            .registrations
            .as_mut()
            .ok_or_else(|| error("java.lang.IllegalStateException", "Shutdown in progress"))?;
        let key = match &path {
            ResolvedPath::Local(p) => (None, p.as_os_str().to_owned()),
            ResolvedPath::Gcs { bucket, path } => (Some(bucket.clone()), OsString::from(path)),
        };
        if r.seen.insert(key) {
            r.paths.push(path);
        }
        Ok(())
    }

    /// Detach first, then visit the recursive shutdown list in reverse order.
    /// Individual failures cannot prevent later entries from being attempted.
    /// The plain local temporary-file registry lives until this owner is dropped.
    pub fn drain(&mut self) -> Result<()> {
        let r = self.registrations.take().ok_or_else(|| {
            null(r#"Cannot invoke "java.util.Collection.toArray()" because "<parameter1>" is null"#)
        })?;
        for entry in r.paths.into_iter().rev() {
            match entry {
                ResolvedPath::Local(p) => {
                    let _ = PicardIOUtils::deleteRecursively(Some(&p));
                }
                ResolvedPath::Gcs { bucket, path } => {
                    if let Some(cleanup) = self.cleanup.as_mut() {
                        let _ = cleanup(&bucket, &path);
                    }
                }
            }
        }
        Ok(())
    }

    pub fn getTempFilePath(
        &mut self,
        directory: Option<&str>,
        prefix: Option<&str>,
        extension: Option<&str>,
    ) -> Result<PicardHtsPath> {
        let extension = extension.ok_or_else(|| {
            null(r#"Cannot invoke "String.startsWith(String)" because "extension" is null"#)
        })?;
        if !extension.starts_with('.') {
            return Err(invalid("The new extension must start with a period '.'"));
        }
        if directory.is_some()
            && (Self::isGcsUrl_string(directory)? || Self::isHadoopUrl(directory)?)
        {
            let candidate = Self::randomRemotePath(directory, prefix, Some(extension))?;
            let path = PicardHtsPath::fromPath(Some(&candidate))?;
            self.register(path.toPath()?)?;
            for (suffix, append) in [
                (FileExtensions::TRIBBLE_INDEX, true),
                (FileExtensions::TABIX_INDEX, true),
                (FileExtensions::BAI_INDEX, true),
                (FileExtensions::BAI_INDEX, false),
                (".md5", true),
            ] {
                let sidecar = PicardHtsPath::replaceExtension(Some(&path), Some(suffix), append)?;
                self.register(sidecar.toPath()?)?;
            }
            return Ok(path);
        }
        let prefix = prefix
            .ok_or_else(|| null(r#"Cannot invoke "String.length()" because "prefix" is null"#))?;
        let prefix = if prefix.encode_utf16().count() >= 3 {
            prefix
        } else {
            "tmp"
        };
        let file = match directory {
            None => self.io.createTempFile(Some(prefix), Some(extension))?,
            Some(dir) => self.io.createTempFileInDirectory(
                Some(prefix),
                Some(extension),
                Some(Path::new(&file_name(dir))),
            )?,
        };
        PicardHtsPath::from_local_file(Some(&file))
    }
    pub fn getTempFilePath_io(
        &mut self,
        directory: Option<&dyn IOPath>,
        prefix: Option<&str>,
        extension: Option<&str>,
    ) -> Result<PicardHtsPath> {
        let dir = directory.ok_or_else(|| {
            null(r#"Cannot invoke "htsjdk.io.IOPath.getURIString()" because "directory" is null"#)
        })?;
        self.getTempFilePath(Some(dir.getURIString()), prefix, extension)
    }
    pub fn getTempFilePath_no_prefix(
        &mut self,
        directory: Option<&str>,
        extension: Option<&str>,
    ) -> Result<PicardHtsPath> {
        self.getTempFilePath(directory, Some(""), extension)
    }
    pub fn getLocalTempFilePath(
        &mut self,
        prefix: Option<&str>,
        extension: Option<&str>,
    ) -> Result<PicardHtsPath> {
        self.getTempFilePath(None, prefix, extension)
    }

    pub fn getRandomGCSDirectory(relativePath: Option<&str>) -> Result<PicardHtsPath> {
        let relative = relativePath.ok_or_else(|| {
            null(r#"Cannot invoke "String.endsWith(String)" because "relativePath" is null"#)
        })?;
        if !relative.ends_with('/') {
            return Err(invalid(&format!(
                "relativePath must end in backslash '/': {relative}"
            )));
        }
        let root = format!("{GCLOUD_PICARD_STAGING_DIRECTORY}{relative}");
        PicardHtsPath::fromPath(Some(&Self::randomRemotePath(
            Some(&root),
            Some(""),
            Some("/"),
        )?))
    }

    pub fn randomRemotePath(
        stagingLocation: Option<&str>,
        prefix: Option<&str>,
        suffix: Option<&str>,
    ) -> Result<ResolvedPath> {
        let child = || -> Result<String> {
            Ok(format!(
                "{}{}{}",
                prefix.unwrap_or("null"),
                uuid()?,
                suffix.unwrap_or("null")
            ))
        };
        if Self::isGcsUrl_string(stagingLocation)? {
            let base = Self::getPathOnGcs(stagingLocation)?;
            return base.resolve(&child()?);
        }
        let location = GATKUtils::nonNull(stagingLocation).map_err(throwable)?;
        if Self::isHadoopUrl(Some(location))? {
            // Java uses Paths.get(String, String...), interpreting "hdfs://"
            // on the default local filesystem, without an HDFS provider.
            let raw = format!("{location}/{}", child()?);
            if raw.contains('\0') {
                return Err(error(
                    "java.nio.file.InvalidPathException",
                    &format!("Nul character not allowed: {raw}"),
                ));
            }
            return Ok(ResolvedPath::Local(file_name(&raw).into()));
        }
        Err(invalid(&format!(
            "Staging location is not remote: {location}"
        )))
    }
    pub fn getPathOnGcs(gcsUrl: Option<&str>) -> Result<ResolvedPath> {
        let url = gcsUrl.ok_or_else(|| {
            null(r#"Cannot invoke "String.split(String, int)" because "gcsUrl" is null"#)
        })?;
        let mut pieces = url.splitn(4, '/');
        let bucket = pieces.nth(2).ok_or_else(|| {
            error(
                "java.lang.ArrayIndexOutOfBoundsException",
                &format!(
                    "Index 2 out of bounds for length {}",
                    url.split('/').count()
                ),
            )
        })?;
        if bucket.starts_with("gs:") {
            return Err(invalid(&format!(
                "Bucket name must not have schema: {bucket}"
            )));
        }
        if bucket.is_empty() {
            return Err(invalid("bucket"));
        }
        Ok(ResolvedPath::Gcs {
            bucket: bucket.to_owned(),
            path: pieces.next().unwrap_or_default().to_owned(),
        })
    }
    pub fn isGcsUrl_string(path: Option<&str>) -> Result<bool> {
        Ok(GATKUtils::nonNull(path)
            .map_err(throwable)?
            .starts_with("gs://"))
    }
    pub fn isGcsUrl(pathSpec: Option<&dyn IOPath>) -> Result<bool> {
        Ok(GATKUtils::nonNull(pathSpec).map_err(throwable)?.getScheme()
            == GOOGLE_CLOUD_STORAGE_FILESYSTEM_SCHEME)
    }
    pub fn isEligibleForPrefetching_io(pathSpec: Option<&dyn IOPath>) -> Result<bool> {
        Ok(Self::isEligibleForPrefetching_scheme(Some(
            GATKUtils::nonNull(pathSpec).map_err(throwable)?.getScheme(),
        )))
    }
    pub fn isEligibleForPrefetching_path(path: Option<&ResolvedPath>) -> Result<bool> {
        let scheme = match GATKUtils::nonNull(path).map_err(throwable)? {
            ResolvedPath::Local(_) => FILE_SCHEME,
            ResolvedPath::Gcs { .. } => GOOGLE_CLOUD_STORAGE_FILESYSTEM_SCHEME,
        };
        Ok(Self::isEligibleForPrefetching_scheme(Some(scheme)))
    }
    pub fn isEligibleForPrefetching_scheme(scheme: Option<&str>) -> bool {
        matches!(
            scheme,
            Some(
                GOOGLE_CLOUD_STORAGE_FILESYSTEM_SCHEME
                    | HTTP_FILESYSTEM_PROVIDER_SCHEME
                    | HTTPS_FILESYSTEM_PROVIDER_SCHEME
            )
        )
    }
    pub fn isHadoopUrl(path: Option<&str>) -> Result<bool> {
        Ok(path
            .ok_or_else(|| {
                null(r#"Cannot invoke "String.startsWith(String)" because "path" is null"#)
            })?
            .starts_with("hdfs://"))
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use std::{cell::RefCell, rc::Rc};
    type U = PicardBucketUtils;

    #[test]
    fn schemes() {
        let j = JavaString::of;
        assert!(is_gcs_url(&j("gs")));
        assert!(!is_gcs_url(&j("GS")));
        for (s, want) in [
            ("gs", true),
            ("http", true),
            ("https", true),
            ("hdfs", false),
            ("file", false),
            ("", false),
        ] {
            assert_eq!(is_eligible_for_prefetching(Some(&j(s))), want, "{s}");
        }
        assert!(!is_eligible_for_prefetching(None));
    }
    #[test]
    fn registration_order_and_identity() {
        let seen = Rc::new(RefCell::new(Vec::new()));
        let out = seen.clone();
        let mut scope = U::with_remote_cleanup(move |b, p| {
            out.borrow_mut().push((b.to_owned(), p.to_owned()));
            Err(invalid("an individual failure"))
        });
        for (bucket, path) in [("a", "/x"), ("a", "/x"), ("b", "/x"), ("b", "/z")] {
            scope
                .register(ResolvedPath::Gcs {
                    bucket: bucket.to_owned(),
                    path: path.to_owned(),
                })
                .unwrap();
        }
        assert_eq!(scope.pending().len(), 3);
        assert!(seen.borrow().is_empty());
        scope.drain().unwrap();
        assert!(scope.pending().is_empty());
        assert_eq!(
            scope
                .register(ResolvedPath::Gcs {
                    bucket: "b".into(),
                    path: "/y".into()
                })
                .unwrap_err()
                .class(),
            "java.lang.IllegalStateException"
        );
        assert_eq!(
            scope.drain().unwrap_err().class(),
            "java.lang.NullPointerException"
        );
        drop(scope);
        assert_eq!(
            *seen.borrow(),
            vec![
                ("b".into(), "/z".into()),
                ("b".into(), "/x".into()),
                ("a".into(), "/x".into())
            ]
        );
    }
    #[test]
    fn sidecars_and_partial_failure_remain_pending_until_drop() {
        let seen = Rc::new(RefCell::new(Vec::new()));
        let out = seen.clone();
        let mut scope = U::with_remote_cleanup(move |b, p| {
            out.borrow_mut().push((b.to_owned(), p.to_owned()));
            Ok(())
        });
        scope
            .getTempFilePath(Some("gs://example/folder/"), Some("x"), Some(".bai"))
            .unwrap();
        assert_eq!(scope.pending().len(), 5);
        let e = scope
            .getTempFilePath(Some("gs://example/path"), None, Some("."))
            .err()
            .unwrap();
        assert_eq!(e.class(), "picard.PicardException");
        assert_eq!(scope.pending().len(), 9);
        assert!(seen.borrow().is_empty());
        drop(scope);
        let v = seen.borrow();
        assert_eq!(v.len(), 9);
        assert!(v[0].1.starts_with("/path/null") && v[0].1.ends_with("..bai"));
        assert!(v[8].1.starts_with("/folder/x") && v[8].1.ends_with(".bai"));
    }
    #[test]
    fn raw_paths_remain_provider_relative() {
        let ResolvedPath::Gcs { bucket, path } =
            U::getPathOnGcs(Some("gs://abucket/dir//leaf%20/")).unwrap()
        else {
            panic!()
        };
        assert_eq!(bucket, "abucket");
        assert_eq!(path, "dir//leaf%20/");
        let ResolvedPath::Gcs { path, .. } =
            U::randomRemotePath(Some("gs://abucket/dir//"), Some(""), Some("/")).unwrap()
        else {
            panic!()
        };
        assert!(path.starts_with("dir//") && path.ends_with('/'));
        let ResolvedPath::Local(path) =
            U::randomRemotePath(Some("hdfs://cluster/f/"), None, None).unwrap()
        else {
            panic!()
        };
        let text = path.to_str().unwrap();
        assert!(text.starts_with("hdfs:/cluster/f/null") && text.ends_with("null"));
    }
    #[test]
    fn invalid_extension_precedes_prefix_or_directory() {
        let mut scope = U::new();
        let error = scope
            .getTempFilePath(Some("gs://"), None, Some("bam"))
            .err()
            .unwrap();
        assert_eq!(error.class(), "java.lang.IllegalArgumentException");
        assert_eq!(
            error.getMessage().unwrap().to_rust_string().unwrap(),
            "The new extension must start with a period '.'"
        );
        assert!(scope.pending().is_empty());
    }
}
