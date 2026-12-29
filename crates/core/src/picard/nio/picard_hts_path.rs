//! Port of `picard/nio/PicardHtsPath.java` (owner: S0C).
// Copyright (c) 2022 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]
use crate::helpers::exceptions::{self, raised};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, HtsPathError, IOPath},
    samtools::util::{HttpTransport, IOUtil, NativeHttpTransport},
};
use rupicard_jdk::java::{
    io::file::{file_name, file_uri, path_uri, unix_child, unix_file_name, unix_sibling},
    lang::throwable::{JavaException, ThrowableRef},
    util::regex::pattern::Pattern,
};
use std::{
    fmt,
    path::{Path, PathBuf},
};

pub const CLASS: &str = "picard.nio.PicardHtsPath";
const IO: &str = "htsjdk.samtools.util.RuntimeIOException";
type Result<T> = std::result::Result<T, ThrowableRef>;

fn missing() -> ThrowableRef {
    ThrowableRef::from(exceptions::without_message(
        "java.lang.NullPointerException",
    ))
}
fn npe(s: &str) -> ThrowableRef {
    raised("java.lang.NullPointerException", s)
}
fn argument(s: &str) -> ThrowableRef {
    raised("java.lang.IllegalArgumentException", s)
}
fn wrapped(cause: ThrowableRef) -> ThrowableRef {
    exceptions::caused(exceptions::error(IO, cause.toString()), cause)
}
fn java(e: JavaException) -> ThrowableRef {
    e.into()
}
fn constructor_error(raw: &str, e: HtsPathError) -> ThrowableRef {
    let cause = if raw.contains('\0') {
        Some(raised(
            "java.nio.file.InvalidPathException",
            format!("Nul character not allowed: {raw}"),
        ))
    } else if raw.ends_with("://") {
        Some(raised(
            "java.net.URISyntaxException",
            format!(
                "Expected authority at index {}: {raw}",
                raw.encode_utf16().count()
            ),
        ))
    } else {
        None
    };
    let error = exceptions::error(e.className(), e.getMessage());
    match cause {
        Some(cause) => exceptions::caused(error, cause),
        None => error.into(),
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ResolvedPath {
    Local(PathBuf),
    Gcs { bucket: String, path: String },
}
impl fmt::Display for ResolvedPath {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Local(p) => p.display().fmt(f),
            Self::Gcs { path, .. } => path.fmt(f),
        }
    }
}

fn validate_child(name: &str) -> Result<()> {
    if name.contains('\0') {
        return Err(raised(
            "java.nio.file.InvalidPathException",
            format!("Nul character not allowed: {name}"),
        ));
    }
    Ok(())
}
impl ResolvedPath {
    fn filename(&self) -> Result<String> {
        let name = match self {
            Self::Local(p) => unix_file_name(p),
            Self::Gcs { path, .. } => Some(
                path.trim_end_matches('/')
                    .rsplit('/')
                    .next()
                    .unwrap_or("")
                    .to_owned(),
            ),
        };
        name.ok_or_else(||npe(r#"Cannot invoke "java.nio.file.Path.toString()" because the return value of "java.nio.file.Path.getFileName()" is null"#))
    }
    fn join(&self, child: &str, sibling: bool) -> Result<Self> {
        Ok(match self {
            Self::Local(p) => {
                validate_child(child)?;
                let child = file_name(child);
                Self::Local(if sibling {
                    unix_sibling(p, &child)
                } else {
                    unix_child(p, &child)
                })
            }
            Self::Gcs { bucket, path } => {
                let parent = if sibling {
                    path.trim_end_matches('/')
                        .rsplit_once('/')
                        .map_or("", |(p, _)| &path[..p.len() + 1])
                } else {
                    path
                };
                let resolved = if child.starts_with('/') {
                    child.to_owned()
                } else if child.is_empty() {
                    parent.to_owned()
                } else if parent.ends_with('/') {
                    format!("{parent}{child}")
                } else {
                    format!("{parent}/{child}")
                };
                Self::Gcs {
                    bucket: bucket.clone(),
                    path: resolved,
                }
            }
        })
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PicardHtsPath {
    path: HtsPath,
}

impl PicardHtsPath {
    pub fn from_raw(raw: Option<&str>) -> Result<Self> {
        let raw = raw.ok_or_else(|| argument("object cannot be null."))?;
        HtsPath::new(raw)
            .map(|path| Self { path })
            .map_err(|e| constructor_error(raw, e))
    }
    pub fn from_hts(original: Option<&HtsPath>) -> Result<Self> {
        let path = HtsPath::copyOf(original.ok_or_else(|| argument("object cannot be null."))?);
        Ok(Self { path })
    }
    pub fn from_local_file(file: Option<&Path>) -> Result<Self> {
        let path = file
            .ok_or_else(|| npe(r#"Cannot invoke "java.io.File.toURI()" because "file" is null"#))?;
        let normalized = file_name(&path.to_string_lossy());
        let uri = file_uri(Path::new(&normalized))
            .map_err(|e| raised("java.io.IOException", e.to_string()))?;
        Self::from_raw(Some(&uri))
    }
    pub fn fromPaths(items: Option<&[Option<&str>]>) -> Result<Vec<Self>> {
        items
            .ok_or_else(missing)?
            .iter()
            .copied()
            .map(Self::from_raw)
            .collect()
    }
    pub fn as_hts(&self) -> &HtsPath {
        &self.path
    }
    pub fn toPath(&self) -> Result<ResolvedPath> {
        let path = &self.path;
        let uri = path.getURIString();
        if path.getScheme().eq_ignore_ascii_case("gs") {
            let (bucket, path) = rupicard_gcs_nio::path::components(uri, path.getURIPath())
                .map_err(|m| argument(&m))?;
            return Ok(ResolvedPath::Gcs { bucket, path });
        }
        let mut local = IOUtil::getPath(uri).map_err(|e| {
            let failure = raised(e.className(), e.getMessage());
            if exceptions::is_subclass(e.className(), "java.io.IOException") {
                wrapped(failure)
            } else {
                failure
            }
        })?;
        // UnixUriUtils removes one literal terminal separator before decoding.
        // The pinned native provider trims separators after decoding.
        if uri.starts_with("file:///") && !local.as_os_str().as_encoded_bytes().ends_with(b"/") {
            let before = uri.strip_suffix('/').unwrap_or(uri);
            if before.ends_with('/') || before.ends_with("%2f") || before.ends_with("%2F") {
                local.push("");
            }
        }
        Ok(ResolvedPath::Local(local))
    }
    pub fn fromPath(input: Option<&ResolvedPath>) -> Result<Self> {
        let uri = match input.ok_or_else(missing)? {
            ResolvedPath::Local(path) => path_uri(&IOUtil::filePath(path))
                .map_err(|e| raised("java.io.IOException", e.to_string()))?,
            ResolvedPath::Gcs { bucket, path } => rupicard_gcs_nio::path::uri(bucket, path),
        };
        Self::from_raw(Some(&uri))
    }
    pub fn isOther(path: Option<&Self>) -> Result<bool> {
        Self::is_other_with_transport(path, &NativeHttpTransport)
    }
    /// The same with the caller's transport for the metadata of a `gs` path. The default one neither
    /// looks for credentials nor sends any, so it sees public objects only.
    ///
    /// A StorageException has the class and message of Picard's, but not always its cause: Java
    /// keeps the whole answer there, or the exception of a failed connection.
    pub fn is_other_with_transport(
        path: Option<&Self>,
        transport: &dyn HttpTransport,
    ) -> Result<bool> {
        Self::is_other_with(path, |bucket, key| {
            HtsPath::readGcsAttributes(bucket, key, transport)
                .map(|attributes| attributes.isOther())
                .map_err(|e| {
                    let failure = exceptions::error(e.className(), e.getMessage());
                    match e.className() {
                        "java.nio.file.NoSuchFileException" => wrapped(failure.into()),
                        "com.google.cloud.storage.StorageException" => {
                            let class =
                                "com.google.api.client.googleapis.json.GoogleJsonResponseException";
                            exceptions::caused(failure, raised(class, e.getMessage()))
                        }
                        _ => failure.into(),
                    }
                })
        })
    }
    pub fn is_other_with(
        path: Option<&Self>,
        gcs: impl FnOnce(&str, &str) -> Result<bool>,
    ) -> Result<bool> {
        let p = path.ok_or_else(|| {
            npe(r#"Cannot invoke "htsjdk.io.IOPath.isPath()" because "ioPath" is null"#)
        })?;
        let h = &p.path;
        if !h.getScheme().eq_ignore_ascii_case("gs") && !h.isPath() {
            return Ok(true);
        }
        let path = match p.toPath() {
            // Then isPath() is false in Java, and nothing asks the storage.
            Err(_) if h.getScheme().eq_ignore_ascii_case("gs") => return Ok(true),
            path => path?,
        };
        match &path{
            ResolvedPath::Gcs{bucket,path}=>gcs(bucket,path),
            ResolvedPath::Local(file)=>std::fs::metadata(file).map(|m|!m.is_dir()&&!m.is_file()&&!m.is_symlink()).map_err(|e|{
                let text=path.to_string();
                let cause=match e.raw_os_error(){
                    Some(2)=>raised("java.nio.file.NoSuchFileException",text),
                    Some(13)=>raised("java.nio.file.AccessDeniedException",text),
                    code=>{
                        let reason=match code{Some(20)=>"Not a directory",Some(40)=>"Too many levels of symbolic links or unable to access attributes of symbolic link",_=>"I/O error"};
                        raised("java.nio.file.FileSystemException",format!("{text}: {reason}"))
                    }
                };
                wrapped(cause)
            })
        }
    }
    pub fn toPaths(paths: Option<&[Option<&Self>]>) -> Result<Vec<ResolvedPath>> {
        paths
            .ok_or_else(missing)?
            .iter()
            .map(|p| p.ok_or_else(missing)?.toPath())
            .collect()
    }
    pub fn replaceExtension(path: Option<&Self>, ext: Option<&str>, append: bool) -> Result<Self> {
        let ext = ext.ok_or_else(|| {
            npe(r#"Cannot invoke "String.startsWith(String)" because "newExtension" is null"#)
        })?;
        if !ext.starts_with('.') {
            return Err(argument("newExtension must start with a dot '.'"));
        }
        let path = path.ok_or_else(|| {
            npe(r#"Cannot invoke "htsjdk.io.IOPath.toPath()" because "path" is null"#)
        })?;
        let old = path.toPath()?.filename()?;
        let new = if append {
            old + ext
        } else {
            let h = &path.path;
            let suffix = h.getExtension().ok_or_else(|| {
                raised(
                    "picard.PicardException",
                    format!(
                        "The original path must have an extension when append = false: {}",
                        h.getURIString()
                    ),
                )
            })?;
            Pattern::compile(&format!("{suffix}$"))
                .and_then(|re| re.replace_all(&old, ext))
                .map_err(java)?
        };
        Self::fromPath(Some(&path.toPath()?.join(&new, true)?))
    }
    pub fn resolve(path: Option<&Self>, relative: Option<&str>) -> Result<Self> {
        let path=path.ok_or_else(||npe(r#"Cannot invoke "picard.nio.PicardHtsPath.toPath()" because "absPath" is null"#))?.toPath()?;
        Self::fromPath(Some(&path.join(relative.ok_or_else(missing)?, false)?))
    }
}

impl ResolvedPath {
    pub fn resolve(&self, child: &str) -> Result<Self> {
        self.join(child, false)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::samtools::util::{HttpError, HttpRequest, HttpResponse};

    #[test]
    fn different_uri_forms_and_copy() {
        let f = PicardHtsPath::from_local_file(Some(Path::new("/a b"))).unwrap();
        assert_eq!(f.as_hts().getURIString(), "file:/a%20b");
        let p = PicardHtsPath::fromPath(Some(&f.toPath().unwrap())).unwrap();
        assert_eq!(p.as_hts().getURIString(), "file:///a%20b");
        assert_eq!(p, PicardHtsPath::from_hts(Some(p.as_hts())).unwrap());
    }
    #[test]
    fn change_last_extension_only() {
        let p = PicardHtsPath::from_raw(Some("/sample.fa.gz")).unwrap();
        assert_eq!(
            PicardHtsPath::replaceExtension(Some(&p), Some(".tmp"), false)
                .unwrap()
                .toPath()
                .unwrap()
                .to_string(),
            "/sample.fa.tmp"
        );
        assert_eq!(
            PicardHtsPath::replaceExtension(Some(&p), Some(".tmp"), true)
                .unwrap()
                .toPath()
                .unwrap()
                .to_string(),
            "/sample.fa.gz.tmp"
        );
        assert_eq!(
            PicardHtsPath::replaceExtension(None, Some("bad"), true)
                .unwrap_err()
                .class(),
            "java.lang.IllegalArgumentException"
        );
    }
    #[test]
    fn encoded_slash_is_preserved() {
        let p = PicardHtsPath::from_raw(Some("file:///items/alpha.txt%2F")).unwrap();
        assert_eq!(p.toPath().unwrap().to_string(), "/items/alpha.txt/");
    }
    /// Observed with Picard, without a network.
    #[test]
    fn gcs_non_paths_and_roots_do_not_contact_storage() {
        for (uri, other) in [
            ("gs://demo-bucket/", false),
            ("gs://demo-bucket/..", false),
            ("gs://a/a", true),
            ("gs://demo-bucket/file#fragment", true),
            ("gs://demo-bucket:8080/a", true),
            ("gs://demo-bucket", false),
            ("GS://demo-bucket/", false),
            ("gs://Demo/a", true),
            ("gs:///a", true),
            ("gs://demo-bucket/dir/.", false),
            ("gs://demo-bucket/a?x=y", true),
        ] {
            let p = PicardHtsPath::from_raw(Some(uri)).unwrap();
            let offline =
                |request: HttpRequest<'_>| -> std::result::Result<HttpResponse, HttpError> {
                    panic!("{uri} asks for {}", request.url)
                };
            let result = PicardHtsPath::is_other_with_transport(Some(&p), &offline);
            assert_eq!(result.unwrap(), other, "{uri}");
        }
    }

    /// The results, classes and first messages were observed with Picard and a storage on this
    /// machine that gives these answers. The message behind `denied` is longer in Java.
    #[test]
    fn gcs_attributes_come_from_the_answers_of_the_storage() {
        let answer = |request: HttpRequest<'_>| -> std::result::Result<HttpResponse, HttpError> {
            let root = "https://storage.googleapis.com/storage/v1/b/demo-bucket/o";
            let (status, body) = match request.url.strip_prefix(root).unwrap() {
                "/obj?projection=full" | "/obj%2F?projection=full" => (200, r#"{"size":"5"}"#),
                "/private?projection=full" => (403, r#"{"error":{"message":"denied"}}"#),
                "?maxResults=1&prefix=dir/&projection=full" => {
                    (200, r#"{"items":[{"name":"dir/x"}]}"#)
                }
                other if other.starts_with('?') => (200, "{}"),
                _ => (404, "{}"),
            };
            Ok(HttpResponse::new(status, "", Vec::new(), body.as_bytes()))
        };
        let storage = "com.google.cloud.storage.StorageException: denied\n\
            Caused by: com.google.api.client.googleapis.json.GoogleJsonResponseException: denied";
        let missing = "htsjdk.samtools.util.RuntimeIOException: java.nio.file.NoSuchFileException: gs://demo-bucket/none\n\
            Caused by: java.nio.file.NoSuchFileException: gs://demo-bucket/none";
        let slashes = "java.lang.IllegalArgumentException: I/O not allowed on dot-dirs or extra slashes when !permitEmptyPathComponents: /a//b";
        for (key, expected) in [
            ("obj", Ok(false)),
            ("obj/", Ok(false)),
            ("dir", Ok(false)),
            ("dir/", Ok(false)),
            ("none", Err(missing)),
            ("private", Err(storage)),
            ("a//b", Err(slashes)),
        ] {
            let p = PicardHtsPath::from_raw(Some(&format!("gs://demo-bucket/{key}"))).unwrap();
            let result = PicardHtsPath::is_other_with_transport(Some(&p), &answer)
                .map_err(|e| crate::helpers::uncaught::describe(&e));
            assert_eq!(result, expected.map_err(str::to_owned), "{key}");
        }
    }

    #[test]
    fn metadata_only_gcs() {
        let f = PicardHtsPath::from_raw(Some("gs://bucket/a//b%23c")).unwrap();
        assert_eq!(f.toPath().unwrap().to_string(), "/a//b#c");
        assert!(
            !PicardHtsPath::is_other_with(Some(&f), |bucket, path| {
                assert_eq!((bucket, path), ("bucket", "/a//b#c"));
                Ok(false)
            })
            .unwrap()
        );
    }
}
