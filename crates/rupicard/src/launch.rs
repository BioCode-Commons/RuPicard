//! The launcher: `rupicard [launcher options] [JVM options] <Tool> [arguments]`
//! (PLAN-v1 4.2 as revised by PLAN-v2 2.4).
//!
//! Splitting the command line:
//! - launcher options, anywhere before the tool: `--dry-run` (print the command,
//!   run nothing) and `--explain-route` (print the decision, run nothing);
//! - JVM options: every token before the tool that starts with `-`, with the
//!   value of the java options that take a separate one (`-cp x`,
//!   `--add-opens x`, ...). `-h` and `--list-commands` are Picard's own and
//!   start the Picard arguments, as they do for `java -jar picard.jar`;
//! - the tool position and its arguments: everything from the first other
//!   token on, passed through untouched. Nothing after it is ever interpreted
//!   by the launcher on the stock route.
//!
//! Refused before anything runs (exit 2): JVM options that would run a
//! different program instead of the pinned jar (`-jar`, `-m`, `--module`,
//! `--source`, `@argfiles`), a separate-value option without its value, and an
//! unknown or disabled `RUPICARD_BACKEND`.
//!
//! Modes (`RUPICARD_BACKEND`):
//! - unset or `stock`: exec `<pinned java> [JVM options] -jar <pinned picard.jar>
//!   [Picard arguments]`, printing nothing of its own;
//! - `rust`: strict. The commit point: inside an implemented envelope the
//!   native JVM starts; otherwise exit 69 before any side effect, with one
//!   fixed line on stderr (and the refusal record when the harness asks for
//!   one). Exit 70 on an internal error (a broken routing table or pins file);
//! - `auto`: refused until the user enables it (exit 2).

use std::ffi::{OsStr, OsString};
use std::io::Write;
use std::os::unix::ffi::OsStrExt;
use std::path::{Path, PathBuf};

use crate::pins::{self, Pins};
use crate::routing::{self, Evaluation, State};
use crate::sha256;
use crate::tool::{Route, Tool};

/// Exit status of a strict-mode refusal (EX_UNAVAILABLE).
pub const EXIT_REFUSED: i32 = 69;
/// Exit status of an internal error (EX_SOFTWARE).
pub const EXIT_INTERNAL: i32 = 70;
/// Exit status of a launcher usage error.
pub const EXIT_USAGE: i32 = 2;

/// The one line a strict-mode refusal prints on stderr.
pub const REFUSAL_LINE: &str = "rupicard: RUPICARD_BACKEND=rust: no native route for this invocation; nothing was run (exit 69). Run with --explain-route for the reason.\n";

/// java options (JDK 17 `java -help` and `java -X`) whose value is the next token.
pub const JAVA_SEPARATE_VALUE: [&str; 15] = [
    "-cp",
    "-classpath",
    "--class-path",
    "-p",
    "--module-path",
    "--upgrade-module-path",
    "--add-modules",
    "--enable-native-access",
    "-d",
    "--describe-module",
    "--add-reads",
    "--add-exports",
    "--add-opens",
    "--limit-modules",
    "--patch-module",
];

/// Picard's own first-position options (PicardCommandLine).
pub const PICARD_TOP_LEVEL: [&str; 2] = ["-h", "--list-commands"];

/// The launcher's own options.
pub const DRY_RUN: &str = "--dry-run";
/// See [`DRY_RUN`].
pub const EXPLAIN_ROUTE: &str = "--explain-route";

/// The backend mode.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    /// Unset or `stock`.
    Stock,
    /// `rust`, strict.
    Rust,
}

impl Mode {
    /// Name for explanations.
    pub fn as_str(self) -> &'static str {
        match self {
            Mode::Stock => "stock",
            Mode::Rust => "rust",
        }
    }
}

/// Reads the mode from the value of `RUPICARD_BACKEND`.
pub fn mode(backend: Option<&OsStr>) -> Result<Mode, String> {
    match backend.map(|b| b.as_bytes()) {
        None | Some(b"stock") => Ok(Mode::Stock),
        Some(b"rust") => Ok(Mode::Rust),
        Some(b"auto") => Err(
            "rupicard: RUPICARD_BACKEND=auto is not enabled (no envelope is eligible for automatic routing); use stock or rust\n"
                .to_string(),
        ),
        Some(_) => Err(format!(
            "rupicard: RUPICARD_BACKEND={} is not a backend; use stock or rust\n",
            backend.map(|b| b.to_string_lossy()).unwrap_or_default()
        )),
    }
}

/// A split command line.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct CommandLine {
    /// `--dry-run` was given.
    pub dry_run: bool,
    /// `--explain-route` was given.
    pub explain: bool,
    /// JVM options in order.
    pub jvm: Vec<OsString>,
    /// Picard's arguments: the tool position and everything after it.
    pub picard: Vec<OsString>,
}

impl CommandLine {
    /// The tool position, if any.
    pub fn tool(&self) -> Option<&OsStr> {
        self.picard.first().map(OsString::as_os_str)
    }

    /// The tool's arguments (after the tool position).
    pub fn tool_args(&self) -> &[OsString] {
        self.picard.get(1..).unwrap_or(&[])
    }
}

/// Splits the launcher's arguments.
pub fn split(argv: &[OsString]) -> Result<CommandLine, String> {
    let mut cl = CommandLine::default();
    let mut i = 0;
    while i < argv.len() {
        let t = argv[i].as_bytes();
        if t == DRY_RUN.as_bytes() {
            cl.dry_run = true;
            i += 1;
            continue;
        }
        if t == EXPLAIN_ROUTE.as_bytes() {
            cl.explain = true;
            i += 1;
            continue;
        }
        if !t.starts_with(b"-") || PICARD_TOP_LEVEL.iter().any(|p| p.as_bytes() == t) {
            break;
        }
        let refuse = t == b"-jar"
            || t == b"-m"
            || t == b"--module"
            || t.starts_with(b"--module=")
            || t == b"--source"
            || t.starts_with(b"--source=");
        if refuse {
            return Err(format!(
                "rupicard: the JVM option {} would run another program; the launcher always runs the pinned picard.jar\n",
                argv[i].to_string_lossy()
            ));
        }
        cl.jvm.push(argv[i].clone());
        if JAVA_SEPARATE_VALUE.iter().any(|o| o.as_bytes() == t) {
            match argv.get(i + 1) {
                Some(v) => cl.jvm.push(v.clone()),
                None => {
                    return Err(format!(
                        "rupicard: the JVM option {} needs a value\n",
                        argv[i].to_string_lossy()
                    ));
                }
            }
            i += 2;
        } else {
            i += 1;
        }
    }
    // java expands @argfiles among its options; one could name another jar.
    if let Some(a) = cl.jvm.iter().find(|a| a.as_bytes().starts_with(b"@")) {
        return Err(format!(
            "rupicard: the JVM option {} is a java @argfile; the launcher does not pass @argfiles to java\n",
            a.to_string_lossy()
        ));
    }
    cl.picard = argv[i..].to_vec();
    Ok(cl)
}

/// The stock command: `<java> [JVM options] -jar <jar> [Picard arguments]`.
pub fn stock_command(p: &Pins, cl: &CommandLine) -> Vec<OsString> {
    let mut v = Vec::with_capacity(cl.jvm.len() + cl.picard.len() + 3);
    v.push(p.java.clone().into_os_string());
    v.extend(cl.jvm.iter().cloned());
    v.push(OsString::from("-jar"));
    v.push(p.picard_jar.clone().into_os_string());
    v.extend(cl.picard.iter().cloned());
    v
}

/// One word quoted for a POSIX shell exactly as Python's `shlex.quote` does:
/// bare if it is non-empty and made only of `A-Za-z0-9_@%+=:,./-`, otherwise in
/// single quotes with each `'` written as `'"'"'`. Bytes are kept as they are.
pub fn shell_quote(word: &OsStr, out: &mut Vec<u8>) {
    let b = word.as_bytes();
    let safe = |c: u8| c.is_ascii_alphanumeric() || b"_@%+=:,./-".contains(&c);
    if !b.is_empty() && b.iter().all(|&c| safe(c)) {
        out.extend_from_slice(b);
        return;
    }
    out.push(b'\'');
    for &c in b {
        if c == b'\'' {
            out.extend_from_slice(b"'\"'\"'");
        } else {
            out.push(c);
        }
    }
    out.push(b'\'');
}

/// The dry-run line: the words quoted and joined by spaces, then a newline.
pub fn dry_run_line(cmd: &[OsString]) -> Vec<u8> {
    let mut out = Vec::new();
    for (i, w) in cmd.iter().enumerate() {
        if i > 0 {
            out.push(b' ');
        }
        shell_quote(w, &mut out);
    }
    out.push(b'\n');
    out
}

/// The launcher's decision: the one commit point.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Decision {
    /// Execute stock Picard.
    Stock {
        /// Why.
        reason: String,
    },
    /// Start the native JVM under this rule.
    Native {
        /// The rule that admitted the invocation.
        rule: String,
        /// Its recorded state.
        state: State,
        /// sha256 of the routing table.
        table_sha256: String,
    },
    /// Strict mode refuses (exit 69).
    Refused {
        /// Why.
        reason: String,
    },
    /// The launcher's own inputs are broken (exit 70).
    Internal {
        /// What is broken.
        reason: String,
    },
}

/// Where the routing tables come from.
pub trait Tables {
    /// The bytes of `routing/<tool>.toml`, None if there is none.
    fn read(&self, tool: &str) -> Result<Option<Vec<u8>>, String>;
}

/// Routing tables in a directory.
pub struct TableDir(pub PathBuf);

impl Tables for TableDir {
    fn read(&self, tool: &str) -> Result<Option<Vec<u8>>, String> {
        let p = self.0.join(format!("{tool}.toml"));
        match std::fs::read(&p) {
            Ok(b) => Ok(Some(b)),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(None),
            Err(e) => Err(format!("cannot read {}: {e}", p.display())),
        }
    }
}

/// Decides an invocation. `registry` is the tool registry (the generated
/// `TOOLS` in production); only a tool whose registry route is not `Stock`
/// can ever be admitted natively.
pub fn decide(
    mode: Mode,
    cl: &CommandLine,
    env: &[(OsString, OsString)],
    registry: &[Tool],
    tables: &dyn Tables,
) -> Decision {
    match mode {
        Mode::Stock => Decision::Stock {
            reason: "RUPICARD_BACKEND is unset or stock".to_string(),
        },
        Mode::Rust => decide_strict(cl, env, registry, tables),
    }
}

fn decide_strict(
    cl: &CommandLine,
    env: &[(OsString, OsString)],
    registry: &[Tool],
    tables: &dyn Tables,
) -> Decision {
    let refused = |reason: String| Decision::Refused { reason };
    let Some(tool_os) = cl.tool() else {
        return refused("no tool name".to_string());
    };
    let Some(name) = tool_os.to_str() else {
        return refused("the tool name is not UTF-8".to_string());
    };
    let Some(tool) = registry.iter().find(|t| t.name == name) else {
        return refused(format!("{name:?} is not a registered Picard tool"));
    };
    let names: Vec<&str> = registry.iter().map(|t| t.name).collect();
    let table = match tables.read(tool.name) {
        Err(e) => return Decision::Internal { reason: e },
        Ok(None) => None,
        Ok(Some(bytes)) => match routing::parse_table(&bytes, tool.name, &names) {
            Ok(t) => Some(t),
            Err(e) => {
                return Decision::Internal {
                    reason: format!("routing/{}.toml: {e}", tool.name),
                };
            }
        },
    };
    if tool.route == Route::Stock {
        return refused(format!(
            "{} is registered stock: it has no native implementation",
            tool.name
        ));
    }
    let Some(table) = table else {
        return refused(format!("{} has no routing table", tool.name));
    };
    let inv = routing::Invocation {
        jvm: &cl.jvm,
        args: cl.tool_args(),
        env,
    };
    match routing::evaluate(&table, &inv, State::Implemented) {
        Evaluation::Matched(rule) => Decision::Native {
            rule: rule.id,
            state: rule.state,
            table_sha256: table.sha256,
        },
        Evaluation::NoMatch(reason) => refused(reason),
    }
}

/// The `--explain-route` text.
pub fn explain(mode: Mode, d: &Decision) -> String {
    let (route, rule, reason) = match d {
        Decision::Stock { reason } => ("stock", "-".to_string(), reason.clone()),
        Decision::Native { rule, state, .. } => (
            "native",
            rule.clone(),
            format!("admitted by rule {rule} (state {})", state.as_str()),
        ),
        Decision::Refused { reason } => ("refused", "-".to_string(), reason.clone()),
        Decision::Internal { reason } => ("internal-error", "-".to_string(), reason.clone()),
    };
    format!(
        "mode: {}\nroute: {route}\nrule: {rule}\nreason: {reason}\n",
        mode.as_str()
    )
}

/// sha256 of the tool arguments as the provenance schema defines it: each
/// argument's bytes followed by one NUL byte.
pub fn argv_sha256(args: &[OsString]) -> String {
    let mut h = sha256::Sha256::new();
    for a in args {
        h.update(a.as_bytes());
        h.update(&[0]);
    }
    h.hex()
}

/// The refusal record (schema rupicard-provenance/1, route refused), written
/// when `RUPICARD_PROVENANCE_OUT` is set.
pub fn refusal_record(
    nonce: &str,
    tool: &str,
    tool_args: &[OsString],
    launcher: &Path,
    launcher_sha256: &str,
) -> String {
    use crate::toml_subset::json_string;
    let mut s = String::from("{\"schema\":\"rupicard-provenance/1\",\"nonce\":");
    json_string(nonce, &mut s);
    s.push_str(",\"phase\":\"end\",\"route\":\"refused\",\"tool\":{\"name\":");
    json_string(tool, &mut s);
    s.push_str("},\"argv_sha256\":\"");
    s.push_str(&argv_sha256(tool_args));
    s.push_str("\",\"artifacts\":{\"launcher\":{\"path\":");
    json_string(&launcher.to_string_lossy(), &mut s);
    s.push_str(",\"sha256\":\"");
    s.push_str(launcher_sha256);
    s.push_str("\"}},\"outcome\":{\"kind\":\"exit\",\"code\":69}}\n");
    s
}

/// Writes a file through a temporary name in the same directory and a rename.
fn write_atomically(path: &Path, data: &[u8]) -> std::io::Result<()> {
    let dir = path.parent().unwrap_or(Path::new("."));
    let name = path
        .file_name()
        .ok_or_else(|| std::io::Error::other("no file name"))?;
    let mut tmp_name = OsString::from(".");
    tmp_name.push(name);
    tmp_name.push(format!(".tmp.{}", std::process::id()));
    let tmp = dir.join(tmp_name);
    let r = (|| {
        let mut f = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&tmp)?;
        f.write_all(data)?;
        f.sync_all()?;
        std::fs::rename(&tmp, path)
    })();
    if r.is_err() {
        let _ = std::fs::remove_file(&tmp);
    }
    r
}

fn env_value<'a>(env: &'a [(OsString, OsString)], name: &str) -> Option<&'a OsStr> {
    env.iter()
        .rev()
        .find(|(n, _)| n == name)
        .map(|(_, v)| v.as_os_str())
}

/// Runs the launcher. Returns only when it does not exec: the exit status.
pub fn main(argv: &[OsString], env: &[(OsString, OsString)]) -> i32 {
    let mut stdout = std::io::stdout().lock();
    let mut stderr = std::io::stderr().lock();
    let mode = match mode(env_value(env, "RUPICARD_BACKEND")) {
        Ok(m) => m,
        Err(msg) => {
            let _ = stderr.write_all(msg.as_bytes());
            return EXIT_USAGE;
        }
    };
    let cl = match split(argv) {
        Ok(c) => c,
        Err(msg) => {
            let _ = stderr.write_all(msg.as_bytes());
            return EXIT_USAGE;
        }
    };
    let decision = decide(
        mode,
        &cl,
        env,
        crate::registry::TOOLS,
        &TableDir(pins::routing_dir()),
    );
    let runs = !cl.dry_run && !cl.explain;
    if cl.explain {
        let _ = stdout.write_all(explain(mode, &decision).as_bytes());
    }
    match decision {
        Decision::Stock { .. } => {
            let p = match pins::load(&pins::pins_path()) {
                Ok(p) => p,
                Err(e) => {
                    let _ = writeln!(stderr, "rupicard: internal error: pins: {e}");
                    return EXIT_INTERNAL;
                }
            };
            let cmd = stock_command(&p, &cl);
            if !runs {
                if cl.dry_run {
                    let _ = stdout.write_all(&dry_run_line(&cmd));
                }
                let _ = stdout.flush();
                return 0;
            }
            drop(stdout);
            drop(stderr);
            exec(&cmd)
        }
        Decision::Refused { .. } => {
            if runs
                && let Some(out) = env_value(env, "RUPICARD_PROVENANCE_OUT")
                && let Err(e) = write_refusal(out, env, &cl)
            {
                let _ = writeln!(stderr, "rupicard: cannot write the refusal record: {e}");
            }
            let _ = stdout.flush();
            let _ = stderr.write_all(REFUSAL_LINE.as_bytes());
            EXIT_REFUSED
        }
        Decision::Native { .. } => {
            // Reached only for a tool registered native with an implemented
            // rule. Before any JVM starts, the pins are verified (PLAN-v2 2.4,
            // item 3): a mismatch is not the verified platform, so strict mode
            // refuses. No tool is registered native until S0A provides the
            // native runtime, so after the check this is an internal error,
            // never a fallback.
            let _ = stdout.flush();
            match pins::load(&pins::pins_path()).map(|p| p.verify()) {
                Err(e) => {
                    let _ = writeln!(stderr, "rupicard: internal error: pins: {e}");
                    return EXIT_INTERNAL;
                }
                Ok(Err(mismatches)) => {
                    for m in mismatches {
                        let _ = writeln!(stderr, "rupicard: pins: {m}");
                    }
                    let _ = stderr.write_all(REFUSAL_LINE.as_bytes());
                    return EXIT_REFUSED;
                }
                Ok(Ok(())) => {}
            }
            let _ = writeln!(
                stderr,
                "rupicard: internal error: the native runtime is not part of this build"
            );
            EXIT_INTERNAL
        }
        Decision::Internal { reason } => {
            let _ = stdout.flush();
            let _ = writeln!(stderr, "rupicard: internal error: {reason}");
            EXIT_INTERNAL
        }
    }
}

fn write_refusal(
    out: &OsStr,
    env: &[(OsString, OsString)],
    cl: &CommandLine,
) -> Result<(), String> {
    let exe = std::env::current_exe().map_err(|e| format!("own executable: {e}"))?;
    let exe_sha = sha256::hex_of_file(&exe).map_err(|e| format!("{}: {e}", exe.display()))?;
    let nonce = env_value(env, "RUPICARD_PROVENANCE_NONCE")
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let tool = cl
        .tool()
        .map(|t| t.to_string_lossy().into_owned())
        .unwrap_or_default();
    let rec = refusal_record(&nonce, &tool, cl.tool_args(), &exe, &exe_sha);
    write_atomically(Path::new(out), rec.as_bytes()).map_err(|e| e.to_string())
}

/// Replaces the process with `cmd`. Returns only on failure.
fn exec(cmd: &[OsString]) -> i32 {
    use std::os::unix::process::CommandExt;
    let err = std::process::Command::new(&cmd[0]).args(&cmd[1..]).exec();
    let _ = writeln!(
        std::io::stderr(),
        "rupicard: internal error: cannot execute {}: {err}",
        Path::new(&cmd[0]).display()
    );
    EXIT_INTERNAL
}
