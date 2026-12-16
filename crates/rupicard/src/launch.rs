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
//! `--source`, and any `@argfile` before the tool: java expands those), a
//! separate-value option without its value, `--dry-run` together with
//! `--explain-route`, an unknown or disabled `RUPICARD_BACKEND`, and under
//! `rust` an invalid `RUPICARD_BATCH_SIZE`. An `@`
//! argument after the tool is Picard's and passes through untouched.
//!
//! The launcher's entry point is `src/bin/rupicard.rs` (`#![no_main]`, the one
//! module allowed `unsafe`, L30): it hands the arguments, the exact
//! environment and the closed standard descriptors to [`run`], and execs the
//! [`Outcome`]. Modes (`RUPICARD_BACKEND`):
//! - unset or `stock`: exec `<pinned java> [JVM options] -jar <pinned
//!   picard.jar> [Picard arguments]` with the process's own environment
//!   pointer, fds, signal dispositions and mask, printing nothing of its own;
//! - `rust`: strict. The commit point: inside an implemented envelope, and if
//!   the preflight of its files passes ([`crate::preflight`]), the native JVM
//!   starts; otherwise exit 69 before any side effect, with one
//!   fixed line on stderr (and the refusal record when the harness asks for
//!   one). Exit 70 on an internal error (a broken routing table or pins file);
//! - `auto`: refused until the user enables it (exit 2).

use std::ffi::{OsStr, OsString};
use std::io::Write;
use std::os::unix::ffi::OsStrExt;
use std::path::{Path, PathBuf};

use crate::approvals::Approvals;
use crate::argschema::ArgSchema;
use crate::ioargs::IoArgs;
use crate::pins::{self, Pins};
use crate::preflight;
use crate::provenance;
use crate::routing::{self, Evaluation, State};
use crate::sha256;
use crate::tool::{Route, Tool};

/// Exit status of a strict-mode refusal (EX_UNAVAILABLE).
pub const EXIT_REFUSED: i32 = 69;
/// Exit status of an internal error (EX_SOFTWARE).
pub const EXIT_INTERNAL: i32 = 70;
/// Exit status of a launcher usage error.
pub const EXIT_USAGE: i32 = 2;

pub(crate) const RECORD_EXISTS: &str =
    "rupicard: RUPICARD_PROVENANCE_OUT already exists; nothing was run\n";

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
    /// Position of each JVM option in the launcher's arguments.
    pub jvm_idx: Vec<usize>,
    /// Picard's arguments: the tool position and everything after it.
    pub picard: Vec<OsString>,
    /// Position of the tool in the launcher's arguments.
    pub picard_start: usize,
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
    let argfile = |a: &OsString| {
        format!(
            "rupicard: the JVM option {} is a java @argfile; the launcher does not pass @argfiles to java\n",
            a.to_string_lossy()
        )
    };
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
        // java expands an @argfile anywhere before the main class or jar, so
        // one before the tool could name another jar or main class.
        if t.starts_with(b"@") {
            return Err(argfile(&argv[i]));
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
        cl.jvm_idx.push(i);
        if JAVA_SEPARATE_VALUE.iter().any(|o| o.as_bytes() == t) {
            match argv.get(i + 1) {
                Some(v) => {
                    if v.as_bytes().starts_with(b"@") {
                        return Err(argfile(v));
                    }
                    cl.jvm.push(v.clone());
                    cl.jvm_idx.push(i + 1);
                }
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
    if cl.dry_run && cl.explain {
        return Err(format!(
            "rupicard: {DRY_RUN} and {EXPLAIN_ROUTE} cannot be combined: {DRY_RUN} prints only the command\n"
        ));
    }
    cl.picard = argv[i..].to_vec();
    cl.picard_start = i;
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
    /// The record would interfere with a native invocation (exit 2).
    InvalidRecord { reason: String },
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

/// What a routing table is checked against: the pinned jar's argument schema,
/// the table of input and output arguments, and the approval records.
pub struct Loaded {
    /// The argument schema.
    pub schema: ArgSchema,
    /// The input and output arguments.
    pub io: IoArgs,
    /// The approval records.
    pub approvals: Approvals,
}

/// Loads a [`Loaded`]; called only when a table is read.
pub type LoadContext<'a> = dyn Fn() -> Result<Loaded, String> + 'a;

/// Loads the schema, the input and output arguments and the approval records,
/// checking that the first two were generated from the pinned jar.
pub fn load_context(
    schema: &Path,
    io: &Path,
    approvals: &Path,
    pinned_jar_sha256: &str,
) -> Result<Loaded, String> {
    let s = ArgSchema::load(schema)?;
    if s.picard_jar_sha256 != pinned_jar_sha256 {
        return Err(format!(
            "{}: generated from the jar {}, but the pinned jar is {pinned_jar_sha256}",
            schema.display(),
            s.picard_jar_sha256
        ));
    }
    let io = IoArgs::load(io, &s)?;
    let approvals = Approvals::load_dir(approvals)?;
    Ok(Loaded {
        schema: s,
        io,
        approvals,
    })
}

/// Decides an invocation. `registry` is the tool registry (the generated
/// `TOOLS` in production); only a tool whose registry route is not `Stock`
/// can ever be admitted natively. `cwd` is the working directory (for
/// relative paths).
pub fn decide(
    mode: Mode,
    cl: &CommandLine,
    env: &[(OsString, OsString)],
    cwd: Option<&Path>,
    registry: &[Tool],
    tables: &dyn Tables,
    context: &LoadContext<'_>,
) -> Decision {
    match mode {
        Mode::Stock => Decision::Stock {
            reason: "RUPICARD_BACKEND is unset or stock".to_string(),
        },
        Mode::Rust => decide_strict(cl, env, cwd, registry, tables, context),
    }
}

fn decide_strict(
    cl: &CommandLine,
    env: &[(OsString, OsString)],
    cwd: Option<&Path>,
    registry: &[Tool],
    tables: &dyn Tables,
    context: &LoadContext<'_>,
) -> Decision {
    let refused = |reason: String| Decision::Refused { reason };
    if let Some(reason) = foreign_rupicard_property(cl, env) {
        return refused(reason);
    }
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
        Ok(Some(bytes)) => {
            let loaded = match context() {
                Ok(c) => c,
                Err(e) => return Decision::Internal { reason: e },
            };
            let ctx = routing::Context {
                registry: &names,
                schema: &loaded.schema,
                io: &loaded.io,
                approvals: &loaded.approvals,
            };
            match routing::parse_table(&bytes, tool.name, &ctx) {
                Ok(t) => Some(t),
                Err(e) => {
                    return Decision::Internal {
                        reason: format!("routing/{}.toml: {e}", tool.name),
                    };
                }
            }
        }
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
        cwd,
    };
    match preflight::admit(&table, &inv, State::Implemented) {
        Ok(Evaluation::Matched(rule, _)) => Decision::Native {
            rule: rule.id,
            state: rule.state,
            table_sha256: table.sha256,
        },
        Ok(Evaluation::NoMatch(reason)) => refused(reason),
        Err(reason) => Decision::InvalidRecord { reason },
    }
}

/// The JVM options of the environment that the `java` launcher reads.
pub const JAVA_OPTION_ENV: [&str; 3] = ["JAVA_TOOL_OPTIONS", "_JAVA_OPTIONS", "JDK_JAVA_OPTIONS"];

/// The `rupicard.*` system properties (`rupicard.core`, `rupicard.route`,
/// `rupicard.launcher`, `rupicard.selftest`) come only from the launcher's own
/// native command line. An invocation that already carries one, in its JVM
/// options or in an environment variable the `java` launcher reads, is never
/// routed natively (S0A, lead ruling on the launcher properties).
pub fn foreign_rupicard_property(cl: &CommandLine, env: &[(OsString, OsString)]) -> Option<String> {
    if let Some(o) = cl
        .jvm
        .iter()
        .find(|o| o.as_encoded_bytes().starts_with(b"-Drupicard."))
    {
        return Some(format!(
            "JVM option {}: rupicard.* properties come only from the launcher",
            o.to_string_lossy()
        ));
    }
    for (n, v) in env {
        if JAVA_OPTION_ENV.iter().any(|e| n == e)
            && v.as_encoded_bytes()
                .windows(11)
                .any(|w| w == b"-Drupicard.")
        {
            return Some(format!(
                "environment variable {} sets a rupicard.* property: they come only from the launcher",
                n.to_string_lossy()
            ));
        }
    }
    None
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
        Decision::InvalidRecord { reason } => ("usage-error", "-".to_string(), reason.clone()),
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

/// A file named in a provenance record: its path and sha256.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Artifact {
    /// Path.
    pub path: PathBuf,
    /// sha256 of its bytes.
    pub sha256: String,
}

impl Artifact {
    /// Hashes the file at `path`.
    pub fn of(path: &Path) -> Result<Artifact, String> {
        Ok(Artifact {
            path: path.to_path_buf(),
            sha256: sha256::hex_of_file(path).map_err(|e| format!("{}: {e}", path.display()))?,
        })
    }
}

/// The refusal record (schema rupicard-provenance/1, route refused), written
/// when `RUPICARD_PROVENANCE_OUT` is set. `launcher` is the launcher binary,
/// `pins` the pins file (L18).
pub fn refusal_record(
    nonce: &str,
    tool: &str,
    tool_args: &[OsString],
    launcher: &Artifact,
    pins: &Artifact,
) -> String {
    use crate::toml_subset::json_string;
    let mut s = String::from("{\"schema\":\"rupicard-provenance/1\",\"nonce\":");
    json_string(nonce, &mut s);
    s.push_str(",\"phase\":\"end\",\"route\":\"refused\",\"tool\":{\"name\":");
    json_string(tool, &mut s);
    s.push_str("},\"argv_sha256\":\"");
    s.push_str(&argv_sha256(tool_args));
    s.push_str("\",\"artifacts\":{");
    for (i, (k, a)) in [("launcher", launcher), ("pins", pins)].iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        json_string(k, &mut s);
        s.push_str(":{\"path\":");
        json_string(&a.path.to_string_lossy(), &mut s);
        s.push_str(",\"sha256\":\"");
        s.push_str(&a.sha256);
        s.push_str("\"}");
    }
    s.push_str("},\"outcome\":{\"kind\":\"exit\",\"code\":69}}\n");
    s
}

fn env_value<'a>(env: &'a [(OsString, OsString)], name: &str) -> Option<&'a OsStr> {
    env.iter()
        .rev()
        .find(|(n, _)| n == name)
        .map(|(_, v)| v.as_os_str())
}

/// What the launcher does after deciding: exit with a status, or exec a
/// program (the entry point, `src/bin/rupicard.rs`, does the exec with the
/// process's original environment pointer).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Outcome {
    /// Exit with this status.
    Exit(i32),
    /// Exec `path` with this exact argv (argv[0] included).
    Exec {
        /// The program.
        path: PathBuf,
        /// Its argument vector.
        argv: Vec<OsString>,
    },
}

/// The process's standard descriptors as they were when it started: true for
/// a closed one. Found with `readlink` on `/proc/self/fd/N`, which opens
/// nothing.
pub fn closed_std_fds() -> [bool; 3] {
    let gone = |n: u8| std::fs::read_link(format!("/proc/self/fd/{n}")).is_err();
    [gone(0), gone(1), gone(2)]
}

/// Standard output and error as the launcher may use them: never written when
/// closed at entry (a file the launcher opened may hold that number), and
/// every write error reported.
struct Out {
    closed: [bool; 3],
}

impl Out {
    fn write(&self, what: &str, bytes: &[u8]) -> Result<(), String> {
        if self.closed[1] {
            return Err(format!(
                "rupicard: cannot write the {what}: standard output is closed\n"
            ));
        }
        let mut o = std::io::stdout().lock();
        o.write_all(bytes)
            .and_then(|()| o.flush())
            .map_err(|e| format!("rupicard: cannot write the {what}: {e}\n"))
    }

    fn say(&self, msg: &str) {
        if !self.closed[2] {
            let mut e = std::io::stderr().lock();
            let _ = e.write_all(msg.as_bytes()).and_then(|()| e.flush());
        }
    }
}

/// This process's environment entries exactly as it was started with them
/// (`/proc/self/environ`), for the route checker; the launcher has them from
/// its entry point. Empty if unreadable.
pub fn process_env() -> Vec<Vec<u8>> {
    std::fs::read("/proc/self/environ")
        .map(|b| {
            b.split(|&c| c == 0)
                .filter(|e| !e.is_empty())
                .map(<[u8]>::to_vec)
                .collect()
        })
        .unwrap_or_default()
}

/// The environment's variables, in order (entries without `=` are not
/// variables).
pub fn env_pairs(entries: &[Vec<u8>]) -> Vec<(OsString, OsString)> {
    use std::os::unix::ffi::OsStringExt;
    entries
        .iter()
        .filter_map(|e| {
            let i = e.iter().position(|&b| b == b'=')?;
            Some((
                OsString::from_vec(e[..i].to_vec()),
                OsString::from_vec(e[i + 1..].to_vec()),
            ))
        })
        .collect()
}

/// The value of `RUPICARD_BACKEND`: None if unset; an error if it is set more
/// than once with different values (which one a program sees depends on how
/// it reads its environment).
pub fn backend_value(env: &[(OsString, OsString)]) -> Result<Option<&OsStr>, String> {
    let mut vals = env
        .iter()
        .filter(|(n, _)| n == "RUPICARD_BACKEND")
        .map(|(_, v)| v.as_os_str());
    let first = vals.next();
    if let Some(f) = first
        && vals.any(|v| v != f)
    {
        return Err(
            "rupicard: RUPICARD_BACKEND is set more than once with different values; set it once\n"
                .to_string(),
        );
    }
    Ok(first)
}

/// Checks `RUPICARD_BATCH_SIZE` in `env` (every value it has there); the
/// error is the one-line message without its newline.
pub fn batch_size(env: &[(OsString, OsString)]) -> Result<(), String> {
    let values: Vec<&OsStr> = env
        .iter()
        .filter(|(n, _)| n == rupicard_boundary::batch::ENV)
        .map(|(_, v)| v.as_os_str())
        .collect();
    rupicard_boundary::batch::requested(&values).map(|_| ())
}

/// The launcher (`src/bin/rupicard.rs` calls this): `args` without argv[0],
/// `env` the process's environment entries exactly as received, `closed` the
/// standard descriptors closed at start. Decides, prints what it has to, and
/// returns the exit status or the stock exec.
pub fn run(args: &[OsString], env_raw: &[Vec<u8>], closed: [bool; 3]) -> Outcome {
    let out = Out { closed };
    let env = env_pairs(env_raw);
    let exit = |msg: &str, code: i32| {
        out.say(msg);
        Outcome::Exit(code)
    };
    let pins_path = pins::pins_path();
    let p = match pins::load(&pins_path) {
        Ok(p) => p,
        Err(e) => {
            return exit(
                &format!("rupicard: internal error: pins: {e}\n"),
                EXIT_INTERNAL,
            );
        }
    };
    let mode = match backend_value(&env).and_then(mode) {
        Ok(m) => m,
        Err(msg) => return exit(&msg, EXIT_USAGE),
    };
    // Under RUPICARD_BACKEND=rust an invalid RUPICARD_BATCH_SIZE is a usage
    // error before anything else, as a conflicting RUPICARD_BACKEND is: no
    // routing, no JVM, no record. Stock never reads it. The core checks it
    // again, first, for a JVM started without the launcher.
    if matches!(mode, Mode::Rust)
        && let Err(msg) = batch_size(&env)
    {
        return exit(&format!("{msg}\n"), EXIT_USAGE);
    }
    let cl = match split(args) {
        Ok(c) => c,
        Err(msg) => return exit(&msg, EXIT_USAGE),
    };
    let runs = !cl.dry_run && !cl.explain;
    // Fail before a stock exec, a native exec or even a strict refusal.
    // The publisher still uses create_new in case the name changes hands.
    if runs && let Some(path) = env_value(&env, provenance::ENV_OUT) {
        match std::fs::symlink_metadata(path) {
            Ok(_) => return exit(RECORD_EXISTS, EXIT_USAGE),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
            Err(_) => {
                return exit(
                    "rupicard: cannot examine RUPICARD_PROVENANCE_OUT\n",
                    EXIT_USAGE,
                );
            }
        }
    }
    let cwd = std::env::current_dir().ok();
    let jar_sha = p.picard_jar_sha256.clone();
    let context = move || {
        load_context(
            &crate::argschema::schema_path(),
            &crate::ioargs::io_args_path(),
            &crate::approvals::approvals_dir(),
            &jar_sha,
        )
    };
    let decision = decide(
        mode,
        &cl,
        &env,
        cwd.as_deref(),
        crate::registry::TOOLS,
        &TableDir(pins::routing_dir()),
        &context,
    );
    if cl.explain
        && let Err(e) = out.write("route explanation", explain(mode, &decision).as_bytes())
    {
        return exit(&e, EXIT_INTERNAL);
    }
    match decision {
        Decision::Stock { .. } => {
            let cmd = stock_command(&p, &cl);
            if cl.dry_run {
                if let Err(e) = out.write("dry-run command", &dry_run_line(&cmd)) {
                    return exit(&e, EXIT_INTERNAL);
                }
                return Outcome::Exit(0);
            }
            if !runs {
                return Outcome::Exit(0);
            }
            Outcome::Exec {
                path: p.java.clone(),
                argv: cmd,
            }
        }
        Decision::Refused { .. } => {
            if runs
                && let Some(o) = env_value(&env, "RUPICARD_PROVENANCE_OUT")
                && let Err(e) = write_refusal(o, &env, &cl, &pins_path)
            {
                if e.kind() == std::io::ErrorKind::AlreadyExists {
                    return exit(RECORD_EXISTS, EXIT_USAGE);
                }
                out.say(&format!("rupicard: cannot write the refusal record: {e}\n"));
            }
            exit(REFUSAL_LINE, EXIT_REFUSED)
        }
        Decision::Native {
            rule, table_sha256, ..
        } => {
            // Reached only for a tool registered native with an implemented
            // rule. Before any JVM starts, the pins are verified (PLAN-v2 2.4,
            // item 3): a mismatch is not the verified platform, so strict mode
            // refuses. Then the native command (S0A, crate::native_exec); a
            // core library or boot jar that is missing is an internal error,
            // never a fallback.
            match p.verify() {
                Err(mismatches) => {
                    for m in mismatches {
                        out.say(&format!("rupicard: pins: {m}\n"));
                    }
                    exit(REFUSAL_LINE, EXIT_REFUSED)
                }
                Ok(()) => match crate::native_exec::command(&p, &cl, &rule, &table_sha256) {
                    Err(e) => exit(&format!("rupicard: internal error: {e}\n"), EXIT_INTERNAL),
                    Ok(cmd) => {
                        if cl.dry_run {
                            if let Err(e) = out.write("dry-run command", &dry_run_line(&cmd)) {
                                return exit(&e, EXIT_INTERNAL);
                            }
                            return Outcome::Exit(0);
                        }
                        if !runs {
                            return Outcome::Exit(0);
                        }
                        Outcome::Exec {
                            path: p.java.clone(),
                            argv: cmd,
                        }
                    }
                },
            }
        }
        Decision::InvalidRecord { reason } => exit(
            &format!("rupicard: RUPICARD_PROVENANCE_OUT {reason}\n"),
            EXIT_USAGE,
        ),
        Decision::Internal { reason } => exit(
            &format!("rupicard: internal error: {reason}\n"),
            EXIT_INTERNAL,
        ),
    }
}

/// The stock exec failed: says so (unless stderr was closed at start) and
/// returns the internal-error status.
pub fn exec_failed(path: &Path, e: std::io::Error) -> i32 {
    Out {
        closed: closed_std_fds(),
    }
    .say(&format!(
        "rupicard: internal error: cannot exec {}: {e}\n",
        path.display()
    ));
    EXIT_INTERNAL
}

fn write_refusal(
    out: &OsStr,
    env: &[(OsString, OsString)],
    cl: &CommandLine,
    pins_path: &Path,
) -> std::io::Result<()> {
    let exe = std::env::current_exe()?;
    let launcher = Artifact::of(&exe).map_err(std::io::Error::other)?;
    let pins = Artifact::of(pins_path).map_err(std::io::Error::other)?;
    let nonce = env_value(env, "RUPICARD_PROVENANCE_NONCE")
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let tool = cl
        .tool()
        .map(|t| t.to_string_lossy().into_owned())
        .unwrap_or_default();
    let rec = refusal_record(&nonce, &tool, cl.tool_args(), &launcher, &pins);
    let path = Path::new(out);
    // Retain the refusal protocol for a stale staging file (M7). Do not
    // reuse or remove it, even though a refusal needs only a first write.
    if std::fs::symlink_metadata(provenance::temporary(path)?).is_ok() {
        return Err(std::io::Error::other(std::io::Error::from_raw_os_error(17)));
    }
    provenance::create(path, rec.as_bytes()).map(drop)
}
