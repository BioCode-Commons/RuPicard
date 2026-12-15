//! The launcher's pins: the JDK and the Picard jar it runs, with their hashes.
//!
//! They come from `layout/launcher.toml` in the checkout the launcher was built
//! from, a file only the lead edits. Nothing here is read from the
//! environment. The stock route uses the paths only; the native route (and
//! `rupicard-route pins`) also verifies every hash and the JVM version before a
//! JVM starts (PLAN-v2 2.4, item 3).
//!
//! Format (every key required, no other key allowed):
//!
//! ```toml
//! schema = "rupicard-launcher-pins/1"
//! java = "/abs/jdk/bin/java"             # must end in /bin/java; the JDK home is two levels up
//! java_sha256 = "<64 hex>"
//! libjvm = "/abs/jdk/lib/server/libjvm.so"
//! libjvm_sha256 = "<64 hex>"
//! java_runtime_version = "17.0.21.1+2"   # JAVA_RUNTIME_VERSION in <JDK home>/release
//! picard_jar = "/abs/picard.jar"
//! picard_jar_sha256 = "<64 hex>"
//! exec_shell = "/usr/bin/dash"           # runs the launcher's entry stub (see `stub`)
//! exec_shell_sha256 = "<64 hex>"
//! exec_env = "/usr/bin/gnuenv"           # GNU env: execs java with the exact environment
//! exec_env_sha256 = "<64 hex>"
//! ```
//!
//! `exec_shell` and `exec_env` are hashed when the stub is written
//! (`rupicard-launch --write-stub`) and by `rupicard-route pins`; java and the
//! jar on the native route. No path may contain `=` or white space.

use std::path::{Path, PathBuf};

use crate::sha256;
use crate::toml_subset::{self, Value};

/// Schema tag of the pins file.
pub const SCHEMA: &str = "rupicard-launcher-pins/1";

const KEYS: [&str; 12] = [
    "schema",
    "java",
    "java_sha256",
    "libjvm",
    "libjvm_sha256",
    "java_runtime_version",
    "picard_jar",
    "picard_jar_sha256",
    "exec_shell",
    "exec_shell_sha256",
    "exec_env",
    "exec_env_sha256",
];

/// The pins.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Pins {
    /// The `java` executable the launcher execs.
    pub java: PathBuf,
    /// Its sha256.
    pub java_sha256: String,
    /// The JVM library that `java` loads.
    pub libjvm: PathBuf,
    /// Its sha256.
    pub libjvm_sha256: String,
    /// `JAVA_RUNTIME_VERSION` of the JDK.
    pub java_runtime_version: String,
    /// The stock Picard jar.
    pub picard_jar: PathBuf,
    /// Its sha256.
    pub picard_jar_sha256: String,
    /// The shell that runs the entry stub.
    pub exec_shell: PathBuf,
    /// Its sha256.
    pub exec_shell_sha256: String,
    /// GNU env, which execs java with the exact environment.
    pub exec_env: PathBuf,
    /// Its sha256.
    pub exec_env_sha256: String,
}

/// Root of the checkout this launcher was built from. The pins and the routing
/// tables are read from there, never from a path the environment names.
pub fn checkout_root() -> PathBuf {
    // CARGO_MANIFEST_DIR is <root>/crates/rupicard, fixed when the binary is built.
    let manifest_dir = Path::new(env!("CARGO_MANIFEST_DIR"));
    manifest_dir
        .parent()
        .and_then(Path::parent)
        .map(Path::to_path_buf)
        .unwrap_or_else(|| manifest_dir.to_path_buf())
}

/// Path of the pins file in the checkout.
pub fn pins_path() -> PathBuf {
    checkout_root().join("layout").join("launcher.toml")
}

/// Directory of the routing tables in the checkout.
pub fn routing_dir() -> PathBuf {
    checkout_root().join("routing")
}

/// Reads and validates a pins file (structure only; no hashing).
pub fn load(path: &Path) -> Result<Pins, String> {
    let bytes = std::fs::read(path).map_err(|e| format!("cannot read {}: {e}", path.display()))?;
    parse(&bytes).map_err(|e| format!("{}: {e}", path.display()))
}

/// Parses the pins document.
pub fn parse(bytes: &[u8]) -> Result<Pins, String> {
    let doc = toml_subset::parse(bytes).map_err(|e| e.to_string())?;
    for (k, _) in doc.entries() {
        if !KEYS.contains(&k.as_str()) {
            return Err(format!("unknown key {k:?}"));
        }
    }
    let s = |k: &str| -> Result<String, String> {
        match doc.get(k) {
            Some(Value::Str(v)) if !v.is_empty() => Ok(v.clone()),
            Some(_) => Err(format!("{k} must be a non-empty string")),
            None => Err(format!("{k} is missing")),
        }
    };
    if s("schema")? != SCHEMA {
        return Err(format!("schema must be {SCHEMA:?}"));
    }
    let abs = |k: &str| -> Result<PathBuf, String> {
        let v = s(k)?;
        if !v.starts_with('/') || v.split('/').any(|c| c == "." || c == "..") {
            return Err(format!(
                "{k} must be an absolute path without . or .. components"
            ));
        }
        if v.contains('=') || v.chars().any(|c| c.is_whitespace() || c.is_control()) {
            return Err(format!("{k} must not contain '=' or white space"));
        }
        Ok(PathBuf::from(v))
    };
    let hex = |k: &str| -> Result<String, String> {
        let v = s(k)?;
        if v.len() != 64
            || !v
                .bytes()
                .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
        {
            return Err(format!("{k} must be 64 lowercase hex digits"));
        }
        Ok(v)
    };
    let java = abs("java")?;
    if !java.to_string_lossy().ends_with("/bin/java") {
        return Err("java must end in /bin/java".to_string());
    }
    Ok(Pins {
        java,
        java_sha256: hex("java_sha256")?,
        libjvm: abs("libjvm")?,
        libjvm_sha256: hex("libjvm_sha256")?,
        java_runtime_version: s("java_runtime_version")?,
        picard_jar: abs("picard_jar")?,
        picard_jar_sha256: hex("picard_jar_sha256")?,
        exec_shell: abs("exec_shell")?,
        exec_shell_sha256: hex("exec_shell_sha256")?,
        exec_env: abs("exec_env")?,
        exec_env_sha256: hex("exec_env_sha256")?,
    })
}

impl Pins {
    /// The JDK home: two levels above `java`.
    pub fn java_home(&self) -> PathBuf {
        self.java
            .parent()
            .and_then(Path::parent)
            .map(Path::to_path_buf)
            .unwrap_or_default()
    }

    /// Verifies every hash and the JVM version. Returns every mismatch found.
    pub fn verify(&self) -> Result<(), Vec<String>> {
        let mut errs = Vec::new();
        for (what, path, want) in [
            ("java", &self.java, &self.java_sha256),
            ("libjvm", &self.libjvm, &self.libjvm_sha256),
            ("picard_jar", &self.picard_jar, &self.picard_jar_sha256),
            ("exec_shell", &self.exec_shell, &self.exec_shell_sha256),
            ("exec_env", &self.exec_env, &self.exec_env_sha256),
        ] {
            match sha256::hex_of_file(path) {
                Ok(got) if &got == want => {}
                Ok(got) => errs.push(format!(
                    "{what} {} has sha256 {got}, pinned {want}",
                    path.display()
                )),
                Err(e) => errs.push(format!("{what} {}: {e}", path.display())),
            }
        }
        match self.runtime_version() {
            Ok(v) if v == self.java_runtime_version => {}
            Ok(v) => errs.push(format!(
                "JAVA_RUNTIME_VERSION is {v:?}, pinned {:?}",
                self.java_runtime_version
            )),
            Err(e) => errs.push(e),
        }
        if errs.is_empty() { Ok(()) } else { Err(errs) }
    }

    /// `JAVA_RUNTIME_VERSION` from `<JDK home>/release`, read without starting a JVM.
    pub fn runtime_version(&self) -> Result<String, String> {
        let release = self.java_home().join("release");
        let text = std::fs::read_to_string(&release)
            .map_err(|e| format!("cannot read {}: {e}", release.display()))?;
        let mut found = None;
        for line in text.lines() {
            if let Some(v) = line.strip_prefix("JAVA_RUNTIME_VERSION=") {
                if found.is_some() {
                    return Err(format!("{}: JAVA_RUNTIME_VERSION twice", release.display()));
                }
                let v = v
                    .strip_prefix('"')
                    .and_then(|v| v.strip_suffix('"'))
                    .ok_or_else(|| {
                        format!("{}: JAVA_RUNTIME_VERSION is not quoted", release.display())
                    })?;
                found = Some(v.to_string());
            }
        }
        found.ok_or_else(|| format!("{}: no JAVA_RUNTIME_VERSION", release.display()))
    }
}
