//! Port of `picard/nio/PicardHtsPath.java` (owner: S0C).
// Copyright (c) 2022 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]
use ruhtsjdk::htsjdk::{
    io::{HtsPath, HtsPathError, IOPath},
    samtools::util::{HttpTransport, IOUtil, NativeHttpTransport},
};
use rupicard_boundary::wire::JavaString;
use rupicard_jdk::java::{
    io::file::{file_name, file_uri, path_uri, unix_child, unix_file_name, unix_sibling},
    lang::{
        j_str::JStr,
        throwable::{JavaException, ThrowableRef},
    },
    util::regex::pattern::Pattern,
};
use std::{
    fmt,
    path::{Path, PathBuf},
    sync::Arc,
};

pub const CLASS: &str = "picard.nio.PicardHtsPath";
const IO: &str = "htsjdk.samtools.util.RuntimeIOException";
type Result<T> = std::result::Result<T, ThrowableRef>;

fn err(class: &'static str, msg: impl Into<JStr>) -> ThrowableRef {
    ThrowableRef::message(class, Some(Arc::new(msg.into())))
}
fn missing() -> ThrowableRef {
    ThrowableRef::message("java.lang.NullPointerException", None)
}
fn npe(s: &str) -> ThrowableRef {
    err("java.lang.NullPointerException", s)
}
fn argument(s: &str) -> ThrowableRef {
    err("java.lang.IllegalArgumentException", s)
}
fn wrapped(cause: ThrowableRef) -> ThrowableRef {
    ThrowableRef::with_cause(IO, Some(Arc::new(cause.toString())), Some(cause))
}
fn java(e: JavaException) -> ThrowableRef {
    ThrowableRef::message(e.class, e.message.map(Arc::new))
}
fn constructor_error(raw: &str, e: HtsPathError) -> ThrowableRef {
    let cause = if raw.contains('\0') {
        Some(err(
            "java.nio.file.InvalidPathException",
            format!("Nul character not allowed: {raw}"),
        ))
    } else if raw.ends_with("://") {
        Some(err(
            "java.net.URISyntaxException",
            format!(
                "Expected authority at index {}: {raw}",
                raw.encode_utf16().count()
            ),
        ))
    } else {
        None
    };
    ThrowableRef::with_cause(e.className(), Some(Arc::new(e.getMessage().into())), cause)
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
        return Err(err(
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

#[derive(Clone, Debug)]
pub struct PicardHtsPath {
    raw: JavaString,
    path: Result<HtsPath>,
}
impl PartialEq for PicardHtsPath {
    fn eq(&self, other: &Self) -> bool {
        match (&self.path, &other.path) {
            (Ok(a), Ok(b)) => a == b,
            _ => self.raw == other.raw,
        }
    }
}
impl Eq for PicardHtsPath {}

impl PicardHtsPath {
    fn ready(path: HtsPath) -> Self {
        Self {
            raw: JavaString::of(path.getRawInputString()),
            path: Ok(path),
        }
    }
    pub fn from_raw(raw: Option<&str>) -> Result<Self> {
        let raw = raw.ok_or_else(|| argument("object cannot be null."))?;
        HtsPath::new(raw)
            .map(Self::ready)
            .map_err(|e| constructor_error(raw, e))
    }
    pub fn from_hts(original: Option<&HtsPath>) -> Result<Self> {
        Ok(Self::ready(HtsPath::copyOf(
            original.ok_or_else(|| argument("object cannot be null."))?,
        )))
    }
    pub fn from_local_file(file: Option<&Path>) -> Result<Self> {
        let path = file
            .ok_or_else(|| npe(r#"Cannot invoke "java.io.File.toURI()" because "file" is null"#))?;
        let normalized = file_name(&path.to_string_lossy());
        let uri = file_uri(Path::new(&normalized))
            .map_err(|e| err("java.io.IOException", e.to_string()))?;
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
        self.path.as_ref().expect("validated PicardHtsPath")
    }
    fn checked(&self) -> Result<&HtsPath> {
        self.path.as_ref().map_err(Clone::clone)
    }
    pub fn toPath(&self) -> Result<ResolvedPath> {
        let path = self.checked()?;
        let uri = path.getURIString();
        if path.getScheme().eq_ignore_ascii_case("gs") {
            let (bucket, path) = rupicard_gcs_nio::path::components(uri, path.getURIPath())
                .map_err(|m| argument(&m))?;
            return Ok(ResolvedPath::Gcs { bucket, path });
        }
        let mut local = IOUtil::getPath(uri).map_err(|e| {
            let failure = err(e.className(), e.getMessage());
            if e.className() == "java.io.IOException" {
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
            ResolvedPath::Local(path) => {
                path_uri(path).map_err(|e| err("java.io.IOException", e.to_string()))?
            }
            ResolvedPath::Gcs { bucket, path } => rupicard_gcs_nio::path::uri(bucket, path),
        };
        Self::from_raw(Some(&uri))
    }
    pub fn isOther(path: Option<&Self>) -> Result<bool> {
        Self::is_other_with_transport(path, &NativeHttpTransport)
    }

    /// Use the same provider behavior with a caller-supplied HTTP transport.
    /// The default transport does not discover or send cloud credentials.
    pub fn is_other_with_transport(
        path: Option<&Self>,
        transport: &dyn HttpTransport,
    ) -> Result<bool> {
        Self::is_other_with(path, |bucket, key| {
            HtsPath::readGcsAttributes(bucket, key, transport)
                .map(|attrs| attrs.isOther())
                .map_err(|e| {
                    let class = e.className();
                    let message = e.getMessage().to_owned();
                    match class {
                        "java.nio.file.NoSuchFileException" => wrapped(err(class, message)),
                        "com.google.cloud.storage.StorageException" => ThrowableRef::with_cause(
                            class,
                            Some(Arc::new(message.clone().into())),
                            Some(err(
                                "com.google.api.client.googleapis.json.GoogleJsonResponseException",
                                message,
                            )),
                        ),
                        _ => err(class, message),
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
        let h = p.checked()?;
        if !h.getScheme().eq_ignore_ascii_case("gs") && !h.isPath() {
            return Ok(true);
        }
        // A rejected GCS authority is not a Path. Picard checks isPath()
        // before requesting attributes, so no metadata lookup occurs.
        let path = match p.toPath() {
            Err(_) if h.getScheme().eq_ignore_ascii_case("gs") => return Ok(true),
            result => result?,
        };
        match &path{
            ResolvedPath::Gcs{bucket,path}=>gcs(bucket,path),
            ResolvedPath::Local(file)=>std::fs::metadata(file).map(|m|!m.is_dir()&&!m.is_file()&&!m.is_symlink()).map_err(|e|{
                let text=path.to_string();
                let cause=match e.raw_os_error(){
                    Some(2)=>err("java.nio.file.NoSuchFileException",text),
                    Some(13)=>err("java.nio.file.AccessDeniedException",text),
                    code=>{
                        let reason=match code{Some(20)=>"Not a directory",Some(40)=>"Too many levels of symbolic links or unable to access attributes of symbolic link",_=>"I/O error"};
                        err("java.nio.file.FileSystemException",format!("{text}: {reason}"))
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
            let h = path.checked()?;
            let suffix = h.getExtension().ok_or_else(|| {
                err(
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

// Older callers still accept the boundary's UTF-16 arguments. All path
// operations are native. Only the caller's error representation needs a token.
use rupicard_boundary::channel::{Channel, Fault, Transport};
fn fault<T: Transport>(ch: &mut Channel<T>, e: ThrowableRef) -> Fault {
    let message = e.getMessage().map(|s| JavaString(s.as_units().to_vec()));
    let cause = if let Some(cause) = e.getCause() {
        match fault(ch, cause) {
            Fault::Thrown(token) => Some(token),
            other => return other,
        }
    } else {
        None
    };
    crate::picard::picard_exception::throwable(ch, e.class(), message.as_ref(), cause.as_ref())
}
impl PicardHtsPath {
    /// For prevalidated legacy arguments only. New callers use from_raw.
    pub fn new(raw: JavaString) -> Self {
        let text = raw.to_string_lossy();
        let path = HtsPath::new(&text).map_err(|e| constructor_error(&text, e));
        Self { raw, path }
    }
    pub fn from_file<T: Transport>(
        ch: &mut Channel<T>,
        file: &JavaString,
    ) -> std::result::Result<Self, Fault> {
        Self::from_local_file(Some(Path::new(&file.to_string_lossy()))).map_err(|e| fault(ch, e))
    }
    pub fn raw_input_string(&self) -> &JavaString {
        &self.raw
    }
    pub fn scheme<T: Transport>(
        &self,
        ch: &mut Channel<T>,
    ) -> std::result::Result<Option<JavaString>, Fault> {
        Ok(Some(JavaString::of(
            self.checked().map_err(|e| fault(ch, e))?.getScheme(),
        )))
    }
    pub fn uri_string<T: Transport>(
        &self,
        ch: &mut Channel<T>,
    ) -> std::result::Result<JavaString, Fault> {
        Ok(JavaString::of(
            self.checked().map_err(|e| fault(ch, e))?.getURIString(),
        ))
    }
    pub fn to_file<T: Transport>(
        &self,
        ch: &mut Channel<T>,
    ) -> std::result::Result<JavaString, Fault> {
        match self.toPath().map_err(|e| fault(ch, e))? {
            ResolvedPath::Local(p) => Ok(JavaString::of(&file_name(&p.to_string_lossy()))),
            ResolvedPath::Gcs { .. } => Err(fault(
                ch,
                ThrowableRef::message("java.lang.UnsupportedOperationException", None),
            )),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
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
    #[test]
    fn gcs_non_paths_and_roots_do_not_contact_storage() {
        for (uri, other) in [
            ("gs://demo-bucket/", false),
            ("gs://demo-bucket/..", false),
            ("gs://a/a", true),
            ("gs://demo-bucket/file#fragment", true),
            ("gs://demo-bucket:8080/a", true),
        ] {
            let p = PicardHtsPath::from_raw(Some(uri)).unwrap();
            assert_eq!(PicardHtsPath::isOther(Some(&p)).unwrap(), other);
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
