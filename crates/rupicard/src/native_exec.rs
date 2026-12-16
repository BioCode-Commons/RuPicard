//! The native route's command (S0A; PLAN-v1 3.1, L18): what the launcher
//! execs when an implemented rule admits an invocation.
//!
//! ```text
//! <pinned java> <JVM options> -Drupicard.core=<core library>
//!     -Drupicard.route=<rule>:<table sha256> -Drupicard.launcher=<launcher>
//!     -cp <boot jar>:<pinned picard.jar> org.rupicard.boot.Boot <Tool> <arguments>
//! ```
//!
//! The user's JVM options come first, exactly as the stock command has them;
//! none of them names a `rupicard.*` property (the launcher sends such an
//! invocation to stock, [`crate::launch::foreign_rupicard_property`]), so the
//! three properties above come only from here. The core library is the one
//! built beside the launcher, the boot jar the checkout's. The core verifies
//! all of it again in process ([`crate::platform`]).

use crate::launch::CommandLine;
use crate::native::BOOT_JAR;
use crate::pins::{self, Pins};
use crate::platform::BOOT_MAIN_CLASS;
use std::ffi::OsString;
use std::path::{Path, PathBuf};

/// File name of the core library: the cdylib of this package, built beside
/// the launcher in the same target directory.
pub const CORE_LIBRARY: &str = "librupicard.so";

/// The native command for this installation: the launcher's own file, the
/// core library beside it, the checkout's boot jar.
pub fn command(
    p: &Pins,
    cl: &CommandLine,
    rule: &str,
    table_sha256: &str,
) -> Result<Vec<OsString>, String> {
    let launcher = std::fs::canonicalize("/proc/self/exe")
        .map_err(|e| format!("cannot resolve the launcher's own file: {e}"))?;
    let dir = launcher
        .parent()
        .ok_or_else(|| format!("the launcher {} has no directory", launcher.display()))?;
    let core = dir.join(CORE_LIBRARY);
    let boot = pins::checkout_root().join(BOOT_JAR);
    command_with(p, cl, rule, table_sha256, &launcher, &core, &boot)
}

/// The native command from explicit parts. Every file must exist and be
/// named by an absolute path without `:` (the class path separator).
pub fn command_with(
    p: &Pins,
    cl: &CommandLine,
    rule: &str,
    table_sha256: &str,
    launcher: &Path,
    core: &Path,
    boot: &Path,
) -> Result<Vec<OsString>, String> {
    let real = |what: &str, f: &Path| -> Result<PathBuf, String> {
        let r = std::fs::canonicalize(f).map_err(|e| format!("the {what} {}: {e}", f.display()))?;
        if !r.is_file() {
            return Err(format!("the {what} {} is not a file", r.display()));
        }
        if r.as_os_str().as_encoded_bytes().contains(&b':') {
            return Err(format!("the {what} path {} contains ':'", r.display()));
        }
        Ok(r)
    };
    let core = real("core library", core)?;
    let boot = real("boot jar", boot)?;
    let jar = real("pinned jar", &p.picard_jar)?;
    let launcher = real("launcher", launcher)?;
    if rule.is_empty() || rule.contains(':') || table_sha256.len() != 64 {
        return Err(format!("malformed route {rule:?}:{table_sha256:?}"));
    }
    let prop = |name: &str, v: &Path| {
        let mut o = OsString::from(format!("-Drupicard.{name}="));
        o.push(v.as_os_str());
        o
    };
    let mut cp = OsString::from(boot.as_os_str());
    cp.push(":");
    cp.push(jar.as_os_str());
    let mut v = Vec::with_capacity(cl.jvm.len() + cl.picard.len() + 8);
    v.push(p.java.clone().into_os_string());
    v.extend(cl.jvm.iter().cloned());
    v.push(prop("core", &core));
    v.push(OsString::from(format!(
        "-Drupicard.route={rule}:{table_sha256}"
    )));
    v.push(prop("launcher", &launcher));
    v.push(OsString::from("-cp"));
    v.push(cp);
    v.push(OsString::from(BOOT_MAIN_CLASS));
    v.extend(cl.picard.iter().cloned());
    Ok(v)
}

/// A directory of one unit test, under TMPDIR. It goes when the test ends,
/// also when the test fails.
#[cfg(test)]
pub(crate) struct Scratch(pub(crate) PathBuf);

#[cfg(test)]
impl Scratch {
    pub(crate) fn new(name: &str) -> Scratch {
        let d = std::env::temp_dir().join(format!("rupicard-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        Scratch(std::fs::canonicalize(&d).unwrap())
    }
}

#[cfg(test)]
impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pins(jar: &Path) -> Pins {
        Pins {
            java: PathBuf::from("/opt/java/bin/java"),
            java_sha256: "0".repeat(64),
            libjvm: PathBuf::from("/opt/java/lib/server/libjvm.so"),
            libjvm_sha256: "0".repeat(64),
            java_runtime_version: "17".into(),
            picard_jar: jar.to_path_buf(),
            picard_jar_sha256: "0".repeat(64),
        }
    }

    #[test]
    fn command_shape() {
        let scratch = Scratch::new("native-exec");
        let d = &scratch.0;
        for f in ["core.so", "boot.jar", "picard.jar", "launcher"] {
            std::fs::write(d.join(f), b"x").unwrap();
        }
        let cl = CommandLine {
            jvm: vec!["-Xmx1g".into()],
            picard: vec!["SortSam".into(), "I=a.bam".into()],
            ..CommandLine::default()
        };
        let sha = "a".repeat(64);
        let v = command_with(
            &pins(&d.join("picard.jar")),
            &cl,
            "coord",
            &sha,
            &d.join("launcher"),
            &d.join("core.so"),
            &d.join("boot.jar"),
        )
        .unwrap();
        let s = |p: &str| d.join(p).display().to_string();
        let want: Vec<String> = vec![
            "/opt/java/bin/java".into(),
            "-Xmx1g".into(),
            format!("-Drupicard.core={}", s("core.so")),
            format!("-Drupicard.route=coord:{sha}"),
            format!("-Drupicard.launcher={}", s("launcher")),
            "-cp".into(),
            format!("{}:{}", s("boot.jar"), s("picard.jar")),
            "org.rupicard.boot.Boot".into(),
            "SortSam".into(),
            "I=a.bam".into(),
        ];
        let got: Vec<String> = v.iter().map(|w| w.to_string_lossy().into_owned()).collect();
        assert_eq!(got, want);
        // a missing file, a ':' in a path and a malformed route are refused
        let e = command_with(
            &pins(&d.join("picard.jar")),
            &cl,
            "coord",
            &sha,
            &d.join("launcher"),
            &d.join("none.so"),
            &d.join("boot.jar"),
        );
        assert!(e.unwrap_err().contains("core library"));
        std::fs::write(d.join("a:b.jar"), b"x").unwrap();
        let e = command_with(
            &pins(&d.join("picard.jar")),
            &cl,
            "coord",
            &sha,
            &d.join("launcher"),
            &d.join("core.so"),
            &d.join("a:b.jar"),
        );
        assert!(e.unwrap_err().contains("contains ':'"));
        let e = command_with(
            &pins(&d.join("picard.jar")),
            &cl,
            "a:b",
            &sha,
            &d.join("launcher"),
            &d.join("core.so"),
            &d.join("boot.jar"),
        );
        assert!(e.unwrap_err().contains("malformed route"));
    }

    #[test]
    fn a_failing_test_leaves_no_directory() {
        let mut seen = PathBuf::new();
        let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let scratch = Scratch::new("scratch");
            std::fs::write(scratch.0.join("x"), b"x").unwrap();
            seen = scratch.0.clone();
            panic!("a failing test");
        }));
        assert!(r.is_err());
        let top = std::fs::canonicalize(std::env::temp_dir()).unwrap();
        assert_eq!(seen.parent(), Some(top.as_path()));
        assert!(!seen.exists(), "left behind: {}", seen.display());
    }
}
