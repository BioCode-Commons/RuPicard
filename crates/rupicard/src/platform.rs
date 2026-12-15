//! The handshake's platform checks (docs/BOUNDARY.md, "Handshake"): the JVM
//! the boot jar runs in must be the pinned one, with the pinned jar behind the
//! boot jar on the class path, and (in process) this very core library.
//! Everything is read from `/proc/<jvm pid>` and the handshake; nothing here
//! starts a process or loads a class. A failed check is an internal error
//! (exit 70): nothing of the tool has run.

use crate::launch::{Artifact, JAVA_SEPARATE_VALUE};
use crate::pins::Pins;
use rupicard_spi::runtime::Handshake;
use std::ffi::OsString;
use std::os::unix::ffi::OsStringExt;
use std::path::{Path, PathBuf};

/// The boot main class.
pub const BOOT_MAIN_CLASS: &str = "org.rupicard.boot.Boot";
/// The stock entry class resource, looked up (not loaded) by the handshake.
pub const ENTRY_RESOURCE: &str = "picard/cmdline/PicardCommandLine.class";

/// What the JVM must be.
#[derive(Clone, Debug)]
pub struct Expected {
    /// The pins (java, libjvm, runtime version, Picard jar).
    pub pins: Pins,
    /// The boot jar this core was built with.
    pub boot_jar: PathBuf,
    /// In process: the core library file holding this code (from
    /// `/proc/self/maps`). None when the Java side is another process (the
    /// test transport), where there is no core library to check.
    pub core: Option<PathBuf>,
}

/// What the checks established; the provenance record reports it.
#[derive(Clone, Debug)]
pub struct Verified {
    /// The JVM's pid.
    pub pid: i64,
    /// Field 22 of `/proc/<pid>/stat`.
    pub start_ticks: u64,
    /// `java.runtime.version`.
    pub jvm_version: String,
    /// The boot jar.
    pub boot_jar: Artifact,
    /// The pinned jar.
    pub pinned_jar: Artifact,
    /// The core library (in process).
    pub core: Option<Artifact>,
    /// The launcher named by `-Drupicard.launcher`, if any.
    pub launcher: Option<Artifact>,
    /// The main class (first word of `sun.java.command`).
    pub main_class: String,
    /// The JVM options from `/proc/<pid>/cmdline` (see [`input_arguments`]).
    pub input_arguments: Vec<String>,
}

fn proc_path(pid: i64, what: &str) -> PathBuf {
    PathBuf::from(format!("/proc/{pid}/{what}"))
}

/// Field 22 (starttime) of `/proc/<pid>/stat`.
pub fn start_ticks(pid: i64) -> Result<u64, String> {
    let p = proc_path(pid, "stat");
    let s = std::fs::read(&p).map_err(|e| format!("{}: {e}", p.display()))?;
    // the command name (field 2) is in parentheses and may hold anything
    let close = s
        .iter()
        .rposition(|&b| b == b')')
        .ok_or_else(|| format!("{}: no command field", p.display()))?;
    let rest = String::from_utf8_lossy(&s[close + 1..]);
    // fields from 3 on
    rest.split_ascii_whitespace()
        .nth(22 - 3)
        .and_then(|f| f.parse().ok())
        .ok_or_else(|| format!("{}: no start time", p.display()))
}

/// The files mapped by process `pid`, in `/proc/<pid>/maps` order, each with
/// its address ranges.
pub fn mappings(pid: &str) -> Result<Vec<(usize, usize, PathBuf)>, String> {
    let p = PathBuf::from(format!("/proc/{pid}/maps"));
    let text = std::fs::read(&p).map_err(|e| format!("{}: {e}", p.display()))?;
    let mut out = Vec::new();
    for line in text.split(|&b| b == b'\n').filter(|l| !l.is_empty()) {
        // address perms offset dev inode path (the path may hold spaces)
        let mut rest: &[u8] = line;
        let mut fields: Vec<&[u8]> = Vec::with_capacity(5);
        for _ in 0..5 {
            let t = trim_spaces(rest);
            let end = t.iter().position(|&b| b == b' ').unwrap_or(t.len());
            fields.push(&t[..end]);
            rest = &t[end..];
        }
        let path = trim_spaces(rest);
        if !path.starts_with(b"/") {
            continue;
        }
        let range = String::from_utf8_lossy(fields[0]);
        let Some((a, b)) = range.split_once('-') else {
            continue;
        };
        let (Ok(lo), Ok(hi)) = (usize::from_str_radix(a, 16), usize::from_str_radix(b, 16)) else {
            continue;
        };
        out.push((lo, hi, PathBuf::from(OsString::from_vec(path.to_vec()))));
    }
    Ok(out)
}

fn trim_spaces(b: &[u8]) -> &[u8] {
    let k = b.iter().position(|&c| c != b' ').unwrap_or(b.len());
    &b[k..]
}

/// The mapped files of `pid` whose name is `name`, deduplicated.
pub fn mapped_named(pid: &str, name: &str) -> Result<Vec<PathBuf>, String> {
    let mut v: Vec<PathBuf> = Vec::new();
    for (_, _, p) in mappings(pid)? {
        if p.file_name().is_some_and(|n| n == name) && !v.contains(&p) {
            v.push(p);
        }
    }
    Ok(v)
}

/// The file of this process mapped at `addr` (the core library in process).
pub fn file_at(addr: usize) -> Result<PathBuf, String> {
    mappings("self")?
        .into_iter()
        .find(|(lo, hi, _)| (*lo..*hi).contains(&addr))
        .map(|(_, _, p)| p)
        .ok_or_else(|| format!("no mapped file holds address {addr:#x}"))
}

/// This code's own file: the core library when loaded by the JVM.
pub fn own_file() -> Result<PathBuf, String> {
    let f: fn() -> Result<PathBuf, String> = own_file;
    file_at(f as usize)
}

/// The JVM options of a `java` command line: the words after `argv[0]` up
/// to the main class (or `-jar`), less the class path option and its value.
/// `RuntimeMXBean` would load `java.management`, so the core reads them here.
pub fn input_arguments(cmdline: &[String]) -> Vec<String> {
    let mut out = Vec::new();
    let mut i = 1;
    while i < cmdline.len() {
        let w = &cmdline[i];
        if !w.starts_with('-') || w == "-jar" {
            break;
        }
        if JAVA_SEPARATE_VALUE.contains(&w.as_str()) {
            if matches!(w.as_str(), "-cp" | "-classpath" | "--class-path") {
                i += 2;
                continue;
            }
            out.push(w.clone());
            if let Some(v) = cmdline.get(i + 1) {
                out.push(v.clone());
            }
            i += 2;
            continue;
        }
        if w.starts_with("--class-path=") {
            i += 1;
            continue;
        }
        out.push(w.clone());
        i += 1;
    }
    out
}

/// `/proc/<pid>/cmdline` as strings (lossy).
pub fn cmdline(pid: i64) -> Result<Vec<String>, String> {
    let p = proc_path(pid, "cmdline");
    let b = std::fs::read(&p).map_err(|e| format!("{}: {e}", p.display()))?;
    Ok(b.split(|&c| c == 0)
        .filter(|w| !w.is_empty())
        .map(|w| String::from_utf8_lossy(w).into_owned())
        .collect())
}

fn real(p: &Path) -> Result<PathBuf, String> {
    std::fs::canonicalize(p).map_err(|e| format!("{}: {e}", p.display()))
}

/// A `file:` URL's path, or the path inside a `jar:file:<jar>!/<entry>` URL
/// with the entry checked. Percent-escapes are decoded.
fn url_path(url: &str, entry: Option<&str>) -> Option<PathBuf> {
    let body = match entry {
        None => url.strip_prefix("file:")?,
        Some(e) => url
            .strip_prefix("jar:file:")?
            .strip_suffix(e)?
            .strip_suffix("!/")?,
    };
    let b = body.as_bytes();
    let mut out = Vec::with_capacity(b.len());
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'%' && i + 2 < b.len() {
            let h = std::str::from_utf8(&b[i + 1..i + 3]).ok()?;
            out.push(u8::from_str_radix(h, 16).ok()?);
            i += 3;
        } else {
            out.push(b[i]);
            i += 1;
        }
    }
    Some(PathBuf::from(OsString::from_vec(out)))
}

/// Runs every check; returns every failure.
pub fn check(h: &Handshake, e: &Expected) -> Result<Verified, Vec<String>> {
    let mut errs = Vec::new();
    let pins = &e.pins;
    let pid = h.pid;
    // the JVM version
    let jvm_version = h.runtime_version.clone().unwrap_or_default();
    if jvm_version != pins.java_runtime_version {
        errs.push(format!(
            "the JVM is {jvm_version:?}, pinned {:?}",
            pins.java_runtime_version
        ));
    }
    // the executable and the JVM library, by path and by content
    match (std::fs::read_link(proc_path(pid, "exe")), real(&pins.java)) {
        (Ok(exe), Ok(want)) if exe == want => match Artifact::of(&exe) {
            Ok(a) if a.sha256 == pins.java_sha256 => {}
            Ok(a) => errs.push(format!(
                "java {} has sha256 {}, pinned {}",
                exe.display(),
                a.sha256,
                pins.java_sha256
            )),
            Err(m) => errs.push(m),
        },
        (Ok(exe), Ok(want)) => errs.push(format!(
            "the JVM runs {}, not the pinned {}",
            exe.display(),
            want.display()
        )),
        (Err(x), _) => errs.push(format!("/proc/{pid}/exe: {x}")),
        (_, Err(m)) => errs.push(m),
    }
    match (
        mapped_named(&pid.to_string(), "libjvm.so"),
        real(&pins.libjvm),
    ) {
        (Ok(libs), Ok(want)) if libs == vec![want.clone()] => match Artifact::of(&want) {
            Ok(a) if a.sha256 == pins.libjvm_sha256 => {}
            Ok(a) => errs.push(format!(
                "libjvm {} has sha256 {}, pinned {}",
                want.display(),
                a.sha256,
                pins.libjvm_sha256
            )),
            Err(m) => errs.push(m),
        },
        (Ok(libs), Ok(want)) => errs.push(format!(
            "the JVM maps {:?} as libjvm.so, not only the pinned {}",
            libs,
            want.display()
        )),
        (Err(m), _) | (_, Err(m)) => errs.push(m),
    }
    // the class path: exactly [boot jar, pinned jar]
    let cp: Vec<&str> = h.class_path.as_deref().unwrap_or("").split(':').collect();
    let boot_want = real(&e.boot_jar);
    let jar_want = real(&pins.picard_jar);
    let mut boot_jar = None;
    let mut pinned_jar = None;
    match (&boot_want, &jar_want) {
        (Ok(bw), Ok(jw)) => {
            let got: Vec<Result<PathBuf, String>> = cp.iter().map(|p| real(Path::new(p))).collect();
            let ok = got.len() == 2
                && got[0].as_ref().is_ok_and(|p| p == bw)
                && got[1].as_ref().is_ok_and(|p| p == jw)
                && cp.iter().all(|p| Path::new(p).is_absolute());
            if !ok {
                errs.push(format!(
                    "the class path is {:?}, not [{}, {}]",
                    h.class_path.as_deref().unwrap_or(""),
                    bw.display(),
                    jw.display()
                ));
            }
            match Artifact::of(jw) {
                Ok(a) if a.sha256 == pins.picard_jar_sha256 => pinned_jar = Some(a),
                Ok(a) => errs.push(format!(
                    "the Picard jar {} has sha256 {}, pinned {}",
                    jw.display(),
                    a.sha256,
                    pins.picard_jar_sha256
                )),
                Err(m) => errs.push(m),
            }
            match Artifact::of(bw) {
                Ok(a) => boot_jar = Some(a),
                Err(m) => errs.push(m),
            }
            // Boot itself came from the boot jar, and Picard's classes from the pinned jar
            match h
                .boot_location
                .as_deref()
                .and_then(|u| url_path(u, None))
                .map(|p| real(&p))
            {
                Some(Ok(p)) if &p == bw => {}
                other => errs.push(format!(
                    "Boot was loaded from {:?}, not {}",
                    other,
                    bw.display()
                )),
            }
            match h
                .entry_resource
                .as_deref()
                .and_then(|u| url_path(u, Some(ENTRY_RESOURCE)))
                .map(|p| real(&p))
            {
                Some(Ok(p)) if &p == jw => {}
                _ => errs.push(format!(
                    "{ENTRY_RESOURCE} resolves to {:?}, not the pinned jar {}",
                    h.entry_resource,
                    jw.display()
                )),
            }
        }
        (Err(m), _) | (_, Err(m)) => errs.push(m.clone()),
    }
    // in process: the library the JVM loaded is this core
    let mut core = None;
    if let Some(want) = &e.core {
        match h.core.as_deref().map(|c| real(Path::new(c))) {
            Some(Ok(p)) if real(want).is_ok_and(|w| w == p) => match Artifact::of(&p) {
                Ok(a) => core = Some(a),
                Err(m) => errs.push(m),
            },
            other => errs.push(format!(
                "rupicard.core is {:?} ({other:?}), but this core is {}",
                h.core,
                want.display()
            )),
        }
    }
    let launcher = match h.launcher.as_deref() {
        None => None,
        Some(l) => match Artifact::of(Path::new(l)) {
            Ok(a) => Some(a),
            Err(m) => {
                errs.push(m);
                None
            }
        },
    };
    let start_ticks = start_ticks(pid).unwrap_or_else(|m| {
        errs.push(m);
        0
    });
    let input_arguments = match cmdline(pid) {
        Ok(c) => input_arguments(&c),
        Err(m) => {
            errs.push(m);
            Vec::new()
        }
    };
    let main_class = h
        .java_command
        .as_deref()
        .and_then(|c| c.split(' ').next())
        .unwrap_or("")
        .to_string();
    if !errs.is_empty() {
        return Err(errs);
    }
    match (boot_jar, pinned_jar) {
        (Some(boot_jar), Some(pinned_jar)) => Ok(Verified {
            pid,
            start_ticks,
            jvm_version,
            boot_jar,
            pinned_jar,
            core,
            launcher,
            main_class,
            input_arguments,
        }),
        _ => Err(vec!["the jars could not be verified".to_string()]),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn s(v: &[&str]) -> Vec<String> {
        v.iter().map(|x| x.to_string()).collect()
    }

    #[test]
    fn input_arguments_skip_the_class_path() {
        let c = s(&[
            "/j/bin/java",
            "-Xmx2g",
            "-cp",
            "a:b",
            "-Drupicard.core=/x.so",
            "--add-opens",
            "java.base/java.lang=ALL-UNNAMED",
            "--class-path=z",
            "org.rupicard.boot.Boot",
            "-Xfoo",
        ]);
        assert_eq!(
            input_arguments(&c),
            s(&[
                "-Xmx2g",
                "-Drupicard.core=/x.so",
                "--add-opens",
                "java.base/java.lang=ALL-UNNAMED"
            ])
        );
    }

    #[test]
    fn urls() {
        assert_eq!(
            url_path("file:/a/b%20c.jar", None),
            Some(PathBuf::from("/a/b c.jar"))
        );
        assert_eq!(
            url_path(
                "jar:file:/p/picard.jar!/picard/cmdline/PicardCommandLine.class",
                Some(ENTRY_RESOURCE)
            ),
            Some(PathBuf::from("/p/picard.jar"))
        );
        assert_eq!(
            url_path("jar:file:/p/x.jar!/other.class", Some(ENTRY_RESOURCE)),
            None
        );
        assert_eq!(url_path("http://x", None), None);
    }

    #[test]
    fn own_process_facts() {
        let me = std::process::id() as i64;
        assert!(start_ticks(me).unwrap() > 0);
        assert!(own_file().unwrap().is_absolute());
    }
}
