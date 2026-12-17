//! The routing language (PLAN-v2 2.4): what a `routing/<Tool>.toml` table may
//! say, how the launcher reads it, and how it decides an invocation before any
//! JVM starts.
//!
//! A rule looks only at the tool name (the table's), the JVM options, the
//! environment, the argument tokens (a weak grammar over exact names) and the
//! spelling of path values. It never opens an input and never resolves a path;
//! the files are looked at afterwards, by the preflight checks the rule asks for
//! ([`crate::preflight`]). Whatever the weak grammar does not recognise is
//! outside every rule.
//!
//! Table format (`schema = "rupicard-routing/1"`; unknown keys are errors):
//!
//! ```toml
//! schema = "rupicard-routing/1"
//! tool = "SortSam"                      # = the file name and a registry name
//!
//! [names]                               # the arguments the weak grammar knows:
//! INPUT = ["I"]                         # Barclay long name = [other names], all checked
//! OUTPUT = ["O"]                        # against the pinned jar's argument schema
//! SORT_ORDER = ["SO"]
//! MAX_RECORDS_IN_RAM = []
//!
//! [[rule]]
//! id = "coordinate-bam"                 # [a-z0-9][a-z0-9._-]*, unique in the table
//! state = "implemented"                 # implemented | verified | eligible (a claim)
//! syntax = "modern"                     # modern | legacy
//! jvm = ["heap", "tmpdir"]              # JVM option classes: heap, stack, gc, tmpdir
//! locale = ["C.UTF-8"]                  # effective locale values admitted
//! locale_unset = false                  # also admit no locale at all (default false)
//! locale_mixed = false                  # opt in to LC_* categories and LANGUAGE
//! timezone_any = false                  # all set TZ values instead of a list
//! timezone = ["UTC"]                    # TZ values admitted (exact; "" is a value)
//! timezone_unset = false                # also admit TZ absent (default false)
//! preflight = ["input-cram"]            # see preflight::Check
//! require = ["INPUT", "OUTPUT"]         # must be present
//! allow = ["SORT_ORDER"]                # may be present
//! [rule.properties]                     # -D<name>=<value> admitted, with their values
//! "user.variant" = ["POSIX"]           # a name on the reviewed list, PROPERTIES
//! [rule.count]                          # occurrences: n, or [min, max]
//! INPUT = 1
//! [rule.range]                          # inclusive, nonnegative bounds
//! MAX_RECORDS_IN_RAM = [1, 2147483647]  # Integer and Long use integers
//! # Double uses two quoted decimal bounds, e.g. PROBABILITY = ["0", "1"]
//! [rule.values]                         # literal values (every occurrence)
//! SORT_ORDER = ["coordinate"]
//! [rule.paths]                          # path spelling (every occurrence matches one)
//! INPUT = ["suffix:.bam", "special:/dev/stdin"]   # plain | dotted | suffix:S | scheme:S | special:/dev/...
//! ```
//!
//! The arguments a rule admits are `require`, `allow` and the keys of `count`,
//! `range`, `values` and `paths`. Any other argument present means the rule does not
//! match: an envelope is a closed set. A rule must admit at least one locale
//! (a value or `locale_unset`) and one time zone.
//!
//! A rule may give a required scalar a fallback, e.g. `[rule.defaults]`
//! with `CREATE_INDEX = "true"`. The literal must match the reviewed
//! constant in the pinned argument schema for that tool. It counts once
//! for require, count and values only when absent. It never changes the
//! command line or the arguments reported to the parser recheck.
//!
//! An admitted argument whose Java type is a path (`File`, `HtsPath`, ...; from
//! the argument schema), or that the table of input and output arguments names
//! ([`crate::ioargs`]; some Strings are paths), must have a `paths` entry, or
//! the table is refused. So is a table whose rule admits an argument of a type
//! in [`argschema::is_opaque_type`]. Whatever the patterns say, a URI (`x://` or `file:`; in
//! those arguments any leading `x:`) is outside every rule, so a `scheme:`
//! pattern admits nothing.
//!
//! States are never inferred and never recorded in the table. `state` is a
//! claim; `verified` and `eligible` hold only when the lead's and the user's
//! approval files back them for the rule's exact envelope (see
//! [`crate::approvals`] and [`envelope_sha256`]). A claim without its record
//! refuses the whole table.
//!
//! Names are checked against the pinned jar's argument schema
//! ([`crate::argschema`]): every `[names]` key must be a long name of the tool,
//! every alias one of that argument's names, never one of Barclay's special
//! arguments (`arguments_file`, `help`, `version`, `showHidden`) or
//! `OPTIONS_FILE`. A non-collection argument can occur at most once.

use std::ffi::{OsStr, OsString};
use std::path::Path;

use crate::approvals::Approvals;
use crate::argschema::{self, ArgSchema};
use crate::ioargs::{Condition, Files, Form, IoArgs, IoUse, MadeOutput};
use crate::preflight::Check;
use crate::sha256;
use crate::toml_subset::{self, Table as TomlTable, Value, json_string};

/// Schema tag of a routing table.
pub const SCHEMA: &str = "rupicard-routing/1";

/// Tag of the canonical envelope text that [`envelope_sha256`] hashes.
pub const ENVELOPE: &str = "rupicard-envelope/3";

/// How a row of [`STOCK_ENV`] names variables. Patterns ignore ASCII case.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EnvName {
    /// This name, in this case.
    Exact,
    /// Every name that starts like this (lower case here).
    Prefix,
    /// Every name with this anywhere in it (lower case here).
    Part,
}

/// The environment variables whose presence alone, the empty value included,
/// sends an invocation to stock, each with who reads it in stock (L284, L286).
/// A row is all that a new name needs; `manifest-map` compares this table with
/// the list of all variables that stock and the JVM read.
///
/// Log4j 2.20 compares the name of every variable with the pattern
/// `(^log4j2?[-._/]?|^org\.apache\.logging\.log4j\.)|(?=AsyncLogger(Config)?\.)`
/// and takes the rest of the name for a setting: LOG4J_LEVEL, log4jLevel and
/// org.apache.logging.log4j.level are one. It looks some names up as they are.
#[rustfmt::skip] // one row, one line: the table is read by a pattern
pub const STOCK_ENV: &[(EnvName, &str, &str)] = &[
    (EnvName::Exact, "LOCPATH", "the C library"),
    (EnvName::Exact, "GCONV_PATH", "the C library"),
    (EnvName::Exact, "NLSPATH", "the C library"),
    (EnvName::Exact, "OUTPUT_CHARSET", "the C library"),
    (EnvName::Exact, "JAVA_TOOL_OPTIONS", "the JVM"),
    (EnvName::Exact, "_JAVA_OPTIONS", "the JVM"),
    (EnvName::Exact, "JDK_JAVA_OPTIONS", "the JVM"),
    (EnvName::Exact, "_JAVA_LAUNCHER_DEBUG", "the JVM"),
    (EnvName::Exact, "JDK_ALTERNATE_VM", "the JVM"),
    (EnvName::Exact, "_JAVA_SR_SIGNUM", "the JVM"),
    (EnvName::Exact, "_JAVA_VERSION_SET", "the JVM"),
    (EnvName::Exact, "_JAVA_SPLASH_FILE", "the JVM"),
    (EnvName::Exact, "_JAVA_SPLASH_JAR", "the JVM"),
    (EnvName::Exact, "IN_GATKLITE_DOCKER", "Picard"),
    (EnvName::Exact, "GOOGLE_APPLICATION_CREDENTIALS", "the cloud library"),
    (EnvName::Exact, "CLOUDSDK_CONFIG", "the cloud library"),
    (EnvName::Exact, "USE_LIBRARY_PATH", "the loader of Intel's library"),
    (EnvName::Prefix, "log4j", "Log4j"),
    (EnvName::Prefix, "org.apache.logging.log4j.", "Log4j"),
    (EnvName::Part, "asynclogger.", "Log4j"),
    (EnvName::Part, "asyncloggerconfig.", "Log4j"),
    (EnvName::Exact, "disableThreadContext", "Log4j"),
    (EnvName::Exact, "disableThreadContextMap", "Log4j"),
    (EnvName::Exact, "disableThreadContextStack", "Log4j"),
    (EnvName::Exact, "isThreadContextMapInheritable", "Log4j"),
    (EnvName::Exact, "logging.auth.username", "Log4j"),
    (EnvName::Exact, "logging.auth.password", "Log4j"),
    (EnvName::Exact, "logging.auth.passwordDecryptor", "Log4j"),
];

/// Who reads a variable of this name in stock, if its presence alone goes to stock.
fn stock_reader(name: &OsStr) -> Option<&'static str> {
    let exact = name.as_encoded_bytes();
    let lower = exact.to_ascii_lowercase();
    STOCK_ENV
        .iter()
        .find(|(how, what, _)| {
            let what = what.as_bytes();
            match how {
                EnvName::Exact => exact == what,
                EnvName::Prefix => lower.starts_with(what),
                EnvName::Part => lower.windows(what.len()).any(|w| w == what),
            }
        })
        .map(|(_, _, reader)| *reader)
}

/// Why this working directory goes to stock, with every path absolute too
/// (L284). The JVM does not start without one. Stock writes it into some
/// command lines and fails on a line feed there. And the JVM decodes its path
/// as it decodes arguments: a command that makes a file there, or reads a
/// relative path, looks in another directory if that goes wrong.
fn cwd_refusal(cwd: Option<&Path>, env: &[(OsString, OsString)]) -> Option<&'static str> {
    let Some(d) = cwd else {
        return Some("the path of the working directory is not known");
    };
    let bytes = d.as_os_str().as_encoded_bytes();
    if bytes.iter().any(u8::is_ascii_control) {
        return Some("the path of the working directory has a control character");
    }
    if d.to_str().is_none() {
        return Some("the path of the working directory is not UTF-8");
    }
    if !bytes.is_ascii() && !jvm_charset_is_utf8(env) {
        return Some(
            "the path of the working directory is not ASCII and the JVM's charset cannot be \
             established as UTF-8 before it starts (the effective LC_CTYPE is not C.UTF-8)",
        );
    }
    None
}

/// Special paths a `special:` pattern may name.
pub const SPECIAL_PATHS: [&str; 4] = ["/dev/stdin", "/dev/stdout", "/dev/stderr", "/dev/null"];

/// Directories whose entries are never plain paths.
pub const SPECIAL_ROOTS: [&str; 3] = ["/dev", "/proc", "/sys"];

/// Argument names no table may declare, in any case: Barclay and Picard read
/// further arguments from their values.
pub const NEVER_NAMES: [&str; 2] = ["arguments_file", "OPTIONS_FILE"];

/// Value suffixes that Barclay expands for a collection argument.
pub const EXPANSION_SUFFIXES: [&str; 2] = [".list", ".args"];

/// Locales under which the pinned JVM decodes its arguments as UTF-8 on every
/// glibc system (the built-in C.UTF-8 locale).
pub const UTF8_LOCALES: [&str; 2] = ["C.UTF-8", "C.utf8"];

/// Heap sizes a heap option may name (`-Xmx<size>`, `-Xms<size>`).
pub const HEAP_SIZES: [&str; 12] = [
    "256m", "512m", "1g", "2g", "3g", "4g", "6g", "8g", "12g", "16g", "24g", "32g",
];

/// Thread stack sizes a stack option may name (`-Xss<size>`).
pub const STACK_SIZES: [&str; 6] = ["256k", "512k", "1m", "2m", "4m", "8m"];

/// The garbage collectors a gc option may select.
pub const GC_OPTIONS: [&str; 3] = ["-XX:+UseSerialGC", "-XX:+UseParallelGC", "-XX:+UseG1GC"];

/// The three recorded states (PLAN-v2 2.4, item 1). Ordered: each includes the one before.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum State {
    /// Merged; strict `rust` mode may run it; nothing is claimed.
    Implemented,
    /// Verified for this envelope (the lead's record).
    Verified,
    /// Marked eligible for automatic routing by the user.
    Eligible,
}

impl State {
    /// The name used in tables.
    pub fn as_str(self) -> &'static str {
        match self {
            State::Implemented => "implemented",
            State::Verified => "verified",
            State::Eligible => "eligible",
        }
    }
}

/// Argument syntax of an invocation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Syntax {
    /// `--NAME value` and `-N value`.
    Modern,
    /// `NAME=value`.
    Legacy,
}

impl Syntax {
    /// The name used in tables.
    pub fn as_str(self) -> &'static str {
        match self {
            Syntax::Modern => "modern",
            Syntax::Legacy => "legacy",
        }
    }
}

/// JVM option classes a rule may admit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum JvmClass {
    /// `-Xmx<size>`, `-Xms<size>` with a size from [`HEAP_SIZES`].
    Heap,
    /// `-Xss<size>` with a size from [`STACK_SIZES`].
    Stack,
    /// One of [`GC_OPTIONS`].
    Gc,
    /// `-Djava.io.tmpdir=<absolute plain path>`.
    Tmpdir,
}

impl JvmClass {
    fn parse(s: &str) -> Option<JvmClass> {
        match s {
            "heap" => Some(JvmClass::Heap),
            "stack" => Some(JvmClass::Stack),
            "gc" => Some(JvmClass::Gc),
            "tmpdir" => Some(JvmClass::Tmpdir),
            _ => None,
        }
    }

    /// The name used in tables.
    pub fn as_str(self) -> &'static str {
        match self {
            JvmClass::Heap => "heap",
            JvmClass::Stack => "stack",
            JvmClass::Gc => "gc",
            JvmClass::Tmpdir => "tmpdir",
        }
    }
}

/// A path-syntax pattern.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PathPattern {
    /// A canonical plain path (see [`is_plain_path`]).
    Plain,
    /// Like a plain path, but with a `.` or `..` component (see
    /// [`is_dotted_path`]).
    Dotted,
    /// Plain, ending in this suffix.
    Suffix(String),
    /// `<scheme>://...`.
    Scheme(String),
    /// Exactly this special path.
    Special(String),
}

impl PathPattern {
    fn parse(s: &str) -> Result<PathPattern, String> {
        if s == "plain" {
            return Ok(PathPattern::Plain);
        }
        if s == "dotted" {
            return Ok(PathPattern::Dotted);
        }
        if let Some(x) = s.strip_prefix("suffix:") {
            if x.is_empty() {
                return Err("suffix: needs a suffix".to_string());
            }
            return Ok(PathPattern::Suffix(x.to_string()));
        }
        if let Some(x) = s.strip_prefix("scheme:") {
            let ok = x.bytes().next().is_some_and(|b| b.is_ascii_lowercase())
                && x.bytes().all(|b| {
                    b.is_ascii_lowercase() || b.is_ascii_digit() || matches!(b, b'+' | b'.' | b'-')
                });
            if !ok {
                return Err(format!("scheme:{x} is not a lowercase URI scheme"));
            }
            return Ok(PathPattern::Scheme(x.to_string()));
        }
        if let Some(x) = s.strip_prefix("special:") {
            if !SPECIAL_PATHS.contains(&x) {
                return Err(format!(
                    "special:{x} is not one of {}",
                    SPECIAL_PATHS.join(", ")
                ));
            }
            return Ok(PathPattern::Special(x.to_string()));
        }
        Err(format!("unknown path pattern {s:?}"))
    }

    /// The pattern as written in a table.
    pub fn as_string(&self) -> String {
        match self {
            PathPattern::Plain => "plain".to_string(),
            PathPattern::Dotted => "dotted".to_string(),
            PathPattern::Suffix(x) => format!("suffix:{x}"),
            PathPattern::Scheme(x) => format!("scheme:{x}"),
            PathPattern::Special(x) => format!("special:{x}"),
        }
    }

    fn matches(&self, v: &str, cwd: Option<&Path>) -> bool {
        match self {
            PathPattern::Plain => is_plain_path(v, cwd),
            PathPattern::Dotted => is_dotted_path(v, cwd),
            PathPattern::Suffix(x) => is_plain_path(v, cwd) && v.ends_with(x.as_str()),
            PathPattern::Scheme(x) => v
                .strip_prefix(x.as_str())
                .is_some_and(|rest| rest.starts_with("://")),
            PathPattern::Special(x) => v == x,
        }
    }
}

fn under_special_root(p: &str) -> bool {
    SPECIAL_ROOTS
        .iter()
        .any(|r| p == *r || p.strip_prefix(r).is_some_and(|rest| rest.starts_with('/')))
}

/// A path in canonical spelling, judged without resolving it: not empty; no
/// control character; no empty component (so no repeated or trailing slash);
/// no `.` or `..` component; no URI scheme (`x:` in the first component); not
/// `/dev`, `/proc` or `/sys` or below. A relative path is plain only if the
/// working directory is known and is not under those directories either.
pub fn is_plain_path(v: &str, cwd: Option<&Path>) -> bool {
    if v.is_empty() || v.chars().any(|c| c.is_control()) {
        return false;
    }
    let (absolute, rest) = match v.strip_prefix('/') {
        Some(r) => (true, r),
        None => (false, v),
    };
    if rest
        .split('/')
        .any(|c| c.is_empty() || c == "." || c == "..")
    {
        return false;
    }
    if rest.split('/').next().is_some_and(|c| c.contains(':')) {
        return false;
    }
    if absolute {
        return !under_special_root(v);
    }
    match cwd.and_then(Path::to_str) {
        Some(d) if d.starts_with('/') => !under_special_root(d) && d != "/",
        _ => false,
    }
}

/// A path that is plain but for `.` or `..` components, at least one of them and
/// none at the end (L108). Where it leads is not judged here: a `..` after a
/// link goes up from where the link ends, which only the preflight can follow.
/// So [`parse_table`] takes the pattern only where the preflight looks.
pub fn is_dotted_path(v: &str, cwd: Option<&Path>) -> bool {
    let dots = |c: &&str| *c == "." || *c == "..";
    let (root, rest) = match v.strip_prefix('/') {
        Some(r) => ("/", r),
        None => ("", v),
    };
    let steps: Vec<&str> = rest.split('/').collect();
    // an empty step is a repeated slash: without the dots it could even look
    // like the start of an absolute path
    if steps.contains(&"") || !steps.iter().any(dots) || steps.last().is_none_or(dots) {
        return false;
    }
    // the same path without those components has to be plain
    let kept: Vec<&str> = steps.into_iter().filter(|c| !dots(c)).collect();
    is_plain_path(&format!("{root}{}", kept.join("/")), cwd)
}

/// One argument the weak grammar knows.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NameDef {
    /// Barclay's long name.
    pub canonical: String,
    /// CompareSAMs.java:91-92 declares two leading file arguments.
    pub positional: bool,
    /// Other names (short name, aliases) the table admits.
    pub aliases: Vec<String>,
    /// A collection argument (from the schema).
    pub collection: bool,
    /// The Java type of a value (from the schema).
    pub java_type: String,
    /// Reviewed literal from the tool's schema, never inferred from a type.
    pub constant: Option<String>,
    /// What the tool does with the files it names, if the table of input and
    /// output arguments names it.
    pub io: Option<IoUse>,
}

impl NameDef {
    /// True if a value is a path as far as is known: the type is a path, or the
    /// table of input and output arguments names the argument.
    pub fn is_path(&self) -> bool {
        self.io.is_some() || argschema::is_path_type(&self.java_type)
    }
}

/// The lead's verification record of a rule (from `layout/verified.toml`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Verification {
    /// sha256 of the gate report.
    pub report_sha256: String,
    /// Trunk commit the gate ran on.
    pub commit: String,
    /// The Astra review.
    pub review: String,
}

/// The user's eligibility record of a rule (from `layout/eligible.toml`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Eligibility {
    /// Reference to the user's decision.
    pub decision: String,
}

#[derive(Clone, Debug, PartialEq, Eq)]
enum Bounds {
    Integer(i64, i64),
    Decimal(String, String),
}

// Only finite, unsigned decimal spellings. These predicates never convert a
// token for the tool. Barclay still gets the original bytes.
fn decimal(s: &str) -> Option<f64> {
    if s.bytes().all(|b| b.is_ascii_digit() || b == b'.') {
        s.parse::<f64>().ok().filter(|v| v.is_finite())
    } else {
        None
    }
}

impl Bounds {
    fn contains(&self, s: &str) -> bool {
        match self {
            Self::Integer(lo, hi) => {
                s.bytes().all(|b| b.is_ascii_digit())
                    && s.parse::<i64>().is_ok_and(|v| (*lo..=*hi).contains(&v))
            }
            Self::Decimal(lo, hi) => decimal(s).is_some_and(|v| {
                decimal(lo).is_some_and(|n| n <= v) && decimal(hi).is_some_and(|n| n >= v)
            }),
        }
    }
}

/// One rule: an envelope and its state.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Rule {
    /// Unique id within the table.
    pub id: String,
    /// Claimed state, backed by the approval files.
    pub state: State,
    /// Argument syntax.
    pub syntax: Syntax,
    /// Admitted JVM option classes.
    pub jvm: Vec<JvmClass>,
    /// Admitted `-D` properties and their values.
    pub properties: Vec<(String, Vec<String>)>,
    /// Admitted effective locales.
    pub locale: Vec<String>,
    /// No locale at all is admitted.
    pub locale_unset: bool,
    /// Admit mixed categories and LANGUAGE, subject to the charset preflight.
    pub locale_mixed: bool,
    /// Admit any set TZ, including the empty value. Absence is separate.
    pub timezone_any: bool,
    /// Admitted `TZ` values.
    pub timezone: Vec<String>,
    /// `TZ` absent is admitted.
    pub timezone_unset: bool,
    /// Arguments that must be present.
    pub require: Vec<String>,
    /// Arguments that may be present.
    pub allow: Vec<String>,
    /// Reviewed literals that stand for missing required scalar arguments.
    pub defaults: Vec<Arg>,
    /// Occurrence counts: name, min, max.
    pub count: Vec<(String, u32, u32)>,
    range: Vec<(String, Bounds)>,
    /// Literal values.
    pub values: Vec<(String, Vec<String>)>,
    /// Path syntax.
    pub paths: Vec<(String, Vec<PathPattern>)>,
    /// Preflight checks of the files.
    pub preflight: Vec<Check>,
    /// sha256 of the rule's envelope (see [`envelope_sha256`]).
    pub envelope_sha256: String,
    /// Present iff the state is verified or eligible.
    pub verification: Option<Verification>,
    /// Present iff the state is eligible.
    pub eligibility: Option<Eligibility>,
}

impl Rule {
    /// True if the rule's verification is recorded for its envelope.
    pub fn is_verified(&self) -> bool {
        self.state >= State::Verified && self.verification.is_some()
    }

    /// True if the user's eligibility is recorded for its envelope.
    pub fn is_eligible(&self) -> bool {
        self.state == State::Eligible && self.verification.is_some() && self.eligibility.is_some()
    }

    fn admits(&self, name: &str) -> bool {
        self.require.iter().any(|n| n == name)
            || self.allow.iter().any(|n| n == name)
            || self.count.iter().any(|(n, _, _)| n == name)
            || self.range.iter().any(|(n, _)| n == name)
            || self.values.iter().any(|(n, _)| n == name)
            || self.paths.iter().any(|(n, _)| n == name)
    }
}

/// A parsed routing table.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Table {
    /// The tool.
    pub tool: String,
    /// The arguments the weak grammar knows.
    pub names: Vec<NameDef>,
    /// The inputs and outputs that have a value when they are not given (by
    /// long name), whether or not the table names them.
    pub defaults: Vec<(String, IoUse)>,
    /// The outputs the tool makes when their arguments are not given, whether
    /// or not the table names them.
    pub made: Vec<MadeOutput>,
    pub(crate) conditions: Vec<(String, Condition, Option<String>)>,
    pub(crate) files: Vec<(Files, IoUse)>,
    /// Rules in file order.
    pub rules: Vec<Rule>,
    /// sha256 of the table file's bytes.
    pub sha256: String,
}

/// What a table is checked against.
pub struct Context<'a> {
    /// Every registered tool name.
    pub registry: &'a [&'a str],
    /// The pinned jar's argument schema.
    pub schema: &'a ArgSchema,
    /// The input and output arguments.
    pub io: &'a IoArgs,
    /// The approval records.
    pub approvals: &'a Approvals,
}

const TABLE_KEYS: [&str; 4] = ["schema", "tool", "names", "rule"];
const RULE_KEYS: [&str; 19] = [
    "id",
    "state",
    "syntax",
    "jvm",
    "properties",
    "locale",
    "locale_unset",
    "locale_mixed",
    "timezone_any",
    "timezone",
    "timezone_unset",
    "require",
    "allow",
    "defaults",
    "count",
    "range",
    "values",
    "paths",
    "preflight",
];

/// A rule id: `[a-z0-9][a-z0-9._-]*`, at most 64 bytes.
pub fn is_rule_id(id: &str) -> bool {
    id.bytes()
        .next()
        .is_some_and(|b| b.is_ascii_lowercase() || b.is_ascii_digit())
        && id.len() <= 64
        && id.bytes().all(|b| {
            b.is_ascii_lowercase() || b.is_ascii_digit() || matches!(b, b'.' | b'_' | b'-')
        })
}

/// Parses and validates a table, including its state claims. `tool` is the
/// name the file is for (its stem).
pub fn parse_table(bytes: &[u8], tool: &str, ctx: &Context<'_>) -> Result<Table, String> {
    let mut t = parse_envelopes(bytes, tool, ctx)?;
    for (i, r) in t.rules.iter_mut().enumerate() {
        back_claim(r, &t.tool, ctx.approvals).map_err(|e| format!("rule {}: {e}", i + 1))?;
    }
    Ok(t)
}

/// Parses and validates a table and computes every rule's envelope, without
/// looking at the approval records (every rule is left unverified).
pub fn parse_envelopes(bytes: &[u8], tool: &str, ctx: &Context<'_>) -> Result<Table, String> {
    let doc = toml_subset::parse(bytes).map_err(|e| e.to_string())?;
    for (k, _) in doc.entries() {
        if !TABLE_KEYS.contains(&k.as_str()) {
            return Err(format!("unknown key {k:?}"));
        }
    }
    match doc.get("schema") {
        Some(Value::Str(s)) if s == SCHEMA => {}
        _ => return Err(format!("schema must be {SCHEMA:?}")),
    }
    let table_tool = match doc.get("tool") {
        Some(Value::Str(s)) => s.clone(),
        _ => return Err("tool must be a string".to_string()),
    };
    if table_tool != tool {
        return Err(format!(
            "tool {table_tool:?} is not the table's file name {tool:?}"
        ));
    }
    if !ctx.registry.contains(&tool) {
        return Err(format!("{tool:?} is not a registered tool"));
    }
    if !ctx.schema.has_tool(tool) {
        return Err(format!(
            "{tool:?} is not in the pinned jar's argument schema"
        ));
    }
    let names = parse_names(doc.get("names"), tool, ctx)?;
    let Some(needs) = ctx.io.needs(tool) else {
        return Err(format!(
            "the table of input and output arguments (layout/io-args.tsv) does not cover {tool}"
        ));
    };
    let rules_v = match doc.get("rule") {
        Some(Value::TableArray(list)) => list,
        Some(_) => return Err("rule must be written as [[rule]] tables".to_string()),
        None => return Err("the table has no [[rule]]".to_string()),
    };
    let mut rules: Vec<Rule> = Vec::new();
    for (i, t) in rules_v.iter().enumerate() {
        let r = parse_rule(t, &names, needs).map_err(|e| format!("rule {}: {e}", i + 1))?;
        if matches!(
            tool,
            "SortVcf"
                | "MergeVcfs"
                | "GatherVcfs"
                | "SplitVcfs"
                | "MakeSitesOnlyVcf"
                | "VcfFormatConverter"
                | "FilterVcf"
        ) && !r.preflight.contains(&Check::Vcf)
        {
            return Err(format!("rule {}: {tool} needs vcf", i + 1));
        }
        if [
            Check::OneLibrary,
            Check::MergeOrderSorted,
            Check::IndexedBamOutput,
            Check::Vcf,
        ]
        .iter()
        .filter(|c| r.preflight.contains(c))
        .count()
            > 1
        {
            return Err(format!("rule {}: conflicting header checks", i + 1));
        }
        // The alignment I/O inventory requires input-cram. A rule for
        // these commands must also justify any multi-reader order.
        if needs.contains(&Check::InputCram)
            && matches!(tool, "MergeSamFiles" | "MarkDuplicates")
            && r.admits("INPUT")
            && !r.count.iter().any(|(n, _, max)| n == "INPUT" && *max <= 1)
            && !r.preflight.contains(&Check::MergeOrderSorted)
        {
            return Err(format!(
                "rule {}: multiple inputs need merge-order-sorted",
                i + 1
            ));
        }
        let sam_reheader = tool == "ReplaceSamHeader"
            && r.paths.iter().any(|(n, p)| {
                n == "INPUT" && matches!(p.as_slice(), [PathPattern::Suffix(ext)] if ext == ".sam")
            });
        if matches!(
            tool,
            "GatherBamFiles" | "ReplaceSamHeader" | "AddOrReplaceReadGroups"
        ) && !sam_reheader
            && r.admits("CREATE_INDEX")
            && !r
                .values
                .iter()
                .any(|(n, v)| n == "CREATE_INDEX" && v == &["false"])
            && !r.preflight.contains(&Check::IndexedBamOutput)
        {
            return Err(format!("rule {}: {tool} needs indexed-bam-output", i + 1));
        }
        // Both tag bodies bind an indexed, uncompressed local reference.
        if matches!(tool, "SetNmMdAndUqTags" | "SetNmAndUqTags")
            && !r.preflight.contains(&Check::ReferenceFastaIndexed)
        {
            return Err(format!(
                "rule {}: {tool} needs reference-fasta-indexed",
                i + 1
            ));
        }
        // FastqToSam.java 307-317, 353-360 discovers both mates by number.
        // The default is false. Only an explicit literal restriction is safe.
        const SEQUENTIAL: &str = "USE_SEQUENTIAL_FASTQS";
        if tool == "FastqToSam"
            && r.admits(SEQUENTIAL)
            && !r
                .values
                .iter()
                .any(|(n, v)| n == SEQUENTIAL && v == &["false"])
        {
            return Err(format!(
                "rule {}: FastqToSam must restrict {SEQUENTIAL} to false until numbered files are checked",
                i + 1
            ));
        }
        if rules.iter().any(|x| x.id == r.id) {
            return Err(format!("rule {}: duplicate id {:?}", i + 1, r.id));
        }
        rules.push(r);
    }
    for r in rules.iter_mut() {
        r.envelope_sha256 =
            sha256::hex_of(rule_envelope(tool, &names, r, ctx.schema, ctx.io).as_bytes());
    }
    Ok(Table {
        tool: table_tool,
        defaults: defaults(tool, ctx.schema, ctx.io),
        made: ctx.io.made(tool),
        conditions: ctx
            .io
            .conditions(tool)
            .map(|(n, c)| {
                (
                    n.to_string(),
                    c.clone(),
                    ctx.schema.arg(tool, n).and_then(|a| a.constant.clone()),
                )
            })
            .collect(),
        files: ctx
            .io
            .groups(tool)
            .map(|g| {
                (
                    g.clone(),
                    ctx.io
                        .io(tool, &g.target)
                        .expect("validated files target")
                        .clone(),
                )
            })
            .collect(),
        names,
        rules,
        sha256: sha256::hex_of(bytes),
    })
}

/// The tool's inputs and outputs that have a value when they are not given.
fn defaults(tool: &str, schema: &ArgSchema, io: &IoArgs) -> Vec<(String, IoUse)> {
    schema
        .tool(tool)
        .iter()
        .filter(|d| d.has_default)
        .filter_map(|d| Some((d.long.clone(), io.io(tool, &d.long)?.clone())))
        .collect()
}

/// Attaches the approval records that back a rule's claimed state, or refuses.
fn back_claim(r: &mut Rule, tool: &str, approvals: &Approvals) -> Result<(), String> {
    if r.state == State::Implemented {
        return Ok(());
    }
    let Some(v) = approvals.verified_for(tool, &r.id, &r.envelope_sha256) else {
        return Err(format!(
            "state {} needs the lead's verification record for this exact envelope \
             (layout/verified.toml: tool {tool}, rule {}, envelope_sha256 {}); none matches",
            r.state.as_str(),
            r.id,
            r.envelope_sha256
        ));
    };
    r.verification = Some(Verification {
        report_sha256: v.report_sha256.clone(),
        commit: v.commit.clone(),
        review: v.review.clone(),
    });
    if r.state == State::Eligible {
        let Some(e) = approvals.eligible_for(v) else {
            return Err(format!(
                "state eligible needs the user's eligibility record for this exact envelope \
                 (layout/eligible.toml: tool {tool}, rule {}, envelope_sha256 {}); none matches",
                r.id, r.envelope_sha256
            ));
        };
        r.eligibility = Some(Eligibility {
            decision: e.decision.clone(),
        });
    }
    Ok(())
}

fn json_list(items: &[String], out: &mut String) {
    out.push('[');
    for (i, s) in items.iter().enumerate() {
        if i > 0 {
            out.push(',');
        }
        json_string(s, out);
    }
    out.push(']');
}

/// The canonical names a rule references, in [names] order.
fn used_names<'a>(names: &'a [NameDef], r: &Rule) -> Vec<&'a NameDef> {
    names.iter().filter(|n| r.admits(&n.canonical)).collect()
}

/// One rule's predicates (not its state) as canonical JSON.
fn rule_json(r: &Rule, s: &mut String) {
    s.push_str("{\"id\":");
    json_string(&r.id, s);
    s.push_str(",\"syntax\":");
    json_string(r.syntax.as_str(), s);
    s.push_str(",\"jvm\":");
    json_list(
        &r.jvm
            .iter()
            .map(|c| c.as_str().to_string())
            .collect::<Vec<_>>(),
        s,
    );
    s.push_str(",\"properties\":[");
    for (j, (n, v)) in r.properties.iter().enumerate() {
        if j > 0 {
            s.push(',');
        }
        s.push('[');
        json_string(n, s);
        s.push(',');
        json_list(v, s);
        s.push(']');
    }
    s.push_str("],\"locale\":");
    json_list(&r.locale, s);
    s.push_str(if r.locale_unset {
        ",\"locale_unset\":true"
    } else {
        ",\"locale_unset\":false"
    });
    // Keep the previous canonical bytes for rules without these opt-ins.
    if r.locale_mixed {
        s.push_str(",\"locale_mixed\":true");
    }
    if r.timezone_any {
        s.push_str(",\"timezone_any\":true");
    }
    s.push_str(",\"timezone\":");
    json_list(&r.timezone, s);
    s.push_str(if r.timezone_unset {
        ",\"timezone_unset\":true"
    } else {
        ",\"timezone_unset\":false"
    });
    s.push_str(",\"require\":");
    json_list(&r.require, s);
    s.push_str(",\"allow\":");
    json_list(&r.allow, s);
    // Preserve the canonical bytes of every rule without defaults.
    if !r.defaults.is_empty() {
        s.push_str(",\"defaults\":[");
        for (i, arg) in r.defaults.iter().enumerate() {
            if i != 0 {
                s.push(',');
            }
            s.push('[');
            json_string(&arg.name, s);
            s.push(',');
            json_string(&arg.value, s);
            s.push(']');
        }
        s.push(']');
    }
    s.push_str(",\"count\":[");
    for (j, (n, lo, hi)) in r.count.iter().enumerate() {
        if j > 0 {
            s.push(',');
        }
        s.push('[');
        json_string(n, s);
        s.push_str(&format!(",{lo},{hi}]"));
    }
    // Existing envelopes are byte-identical when no range is specified.
    if !r.range.is_empty() {
        s.push_str("],\"range\":[");
        for (j, (n, bounds)) in r.range.iter().enumerate() {
            if j > 0 {
                s.push(',');
            }
            s.push('[');
            json_string(n, s);
            match bounds {
                Bounds::Integer(lo, hi) => s.push_str(&format!(",{lo},{hi}]")),
                Bounds::Decimal(lo, hi) => {
                    s.push(',');
                    json_string(lo, s);
                    s.push(',');
                    json_string(hi, s);
                    s.push(']');
                }
            }
        }
    }
    s.push_str("],\"values\":[");
    for (j, (n, v)) in r.values.iter().enumerate() {
        if j > 0 {
            s.push(',');
        }
        s.push('[');
        json_string(n, s);
        s.push(',');
        json_list(v, s);
        s.push(']');
    }
    s.push_str("],\"paths\":[");
    for (j, (n, v)) in r.paths.iter().enumerate() {
        if j > 0 {
            s.push(',');
        }
        s.push('[');
        json_string(n, s);
        s.push(',');
        json_list(&v.iter().map(PathPattern::as_string).collect::<Vec<_>>(), s);
        s.push(']');
    }
    s.push_str("],\"preflight\":");
    json_list(
        &r.preflight
            .iter()
            .map(|c| c.as_str().to_string())
            .collect::<Vec<_>>(),
        s,
    );
    s.push('}');
}

/// The canonical envelope text of one rule (`rupicard-envelope/3`):
/// `{"envelope":..,"grammar":..,"tool":..,"args_schema_sha256":..,
/// "io_args_sha256":..,"names":[..],"rule":{..}}`.
/// It covers the tool, the rule's own predicates (not its
/// state), the [names] entries the rule references (long name, aliases,
/// collection), the argument-schema rows of those names, and the tool's `needs`
/// row and those names' rows in the table of input and output arguments (with
/// the rows of inputs and outputs that have a default and the tool's `made`,
/// `when` and `files` rows and their dependencies: the preflight looks at them in every invocation). Other rules and
/// other names are not part of it: a rule admits an invocation by its own
/// predicates alone (an invocation using any other name is not admitted), so
/// editing another rule never changes what this one admits.
fn rule_envelope(
    tool: &str,
    names: &[NameDef],
    r: &Rule,
    schema: &ArgSchema,
    io: &IoArgs,
) -> String {
    let used = used_names(names, r);
    let defaults = defaults(tool, schema, io);
    let longs: Vec<&str> = used
        .iter()
        .map(|n| n.canonical.as_str())
        .chain(defaults.iter().map(|(n, _)| n.as_str()))
        .chain(io.dependencies(tool))
        .collect();
    let mut s = String::from("{\"envelope\":");
    json_string(ENVELOPE, &mut s);
    s.push_str(",\"grammar\":");
    json_string(SCHEMA, &mut s);
    s.push_str(",\"tool\":");
    json_string(tool, &mut s);
    s.push_str(",\"args_schema_sha256\":");
    json_string(&schema.rows_sha256(tool, &longs), &mut s);
    s.push_str(",\"io_args_sha256\":");
    json_string(&io.rows_sha256(tool, &longs), &mut s);
    s.push_str(",\"names\":[");
    for (i, n) in used.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        s.push('[');
        json_string(&n.canonical, &mut s);
        s.push(',');
        json_list(&n.aliases, &mut s);
        s.push(',');
        s.push_str(if n.collection { "true" } else { "false" });
        s.push(']');
    }
    s.push_str("],\"rule\":");
    rule_json(r, &mut s);
    s.push('}');
    s
}

/// The canonical envelope text of one rule of a parsed table (see
/// [`rule_envelope`]), or None if the table has no such rule.
pub fn envelope_of(table: &Table, rule: &str, schema: &ArgSchema, io: &IoArgs) -> Option<String> {
    let r = table.rules.iter().find(|r| r.id == rule)?;
    Some(rule_envelope(&table.tool, &table.names, r, schema, io))
}

/// sha256 of [`envelope_of`]: what an approval record names.
pub fn envelope_sha256(
    table: &Table,
    rule: &str,
    schema: &ArgSchema,
    io: &IoArgs,
) -> Option<String> {
    envelope_of(table, rule, schema, io).map(|e| sha256::hex_of(e.as_bytes()))
}

fn is_arg_name(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_')
}

fn never_name(n: &str) -> bool {
    NEVER_NAMES.iter().any(|x| n.eq_ignore_ascii_case(x))
}

fn parse_names(v: Option<&Value>, tool: &str, ctx: &Context<'_>) -> Result<Vec<NameDef>, String> {
    let t = match v {
        None => return Ok(Vec::new()),
        Some(Value::Table(t)) => t,
        Some(_) => return Err("names must be a table".to_string()),
    };
    let mut out: Vec<NameDef> = Vec::new();
    let mut seen: Vec<String> = Vec::new();
    for (k, v) in t.entries() {
        let aliases =
            str_list(v).ok_or_else(|| format!("names.{k} must be an array of strings"))?;
        for n in std::iter::once(k).chain(aliases.iter()) {
            if !is_arg_name(n) {
                return Err(format!("names.{k}: {n:?} is not an argument name"));
            }
            if never_name(n) {
                return Err(format!(
                    "names.{k}: {n} is never recognised (Barclay reads more arguments from its \
                     value; such an invocation goes to stock)"
                ));
            }
            if seen.iter().any(|s| s == n) {
                return Err(format!("names.{k}: {n:?} is named twice"));
            }
            seen.push(n.clone());
        }
        let def = ctx.schema.arg(tool, k).ok_or_else(|| {
            format!("names.{k}: {tool} has no argument with the long name {k} in the pinned jar's schema")
        })?;
        if def.special {
            return Err(format!(
                "names.{k}: {k} is one of Barclay's special arguments and is never recognised"
            ));
        }
        for a in &aliases {
            if !def.aliases.contains(a) {
                return Err(format!(
                    "names.{k}: {a:?} is not a name of {k} in the pinned jar's schema"
                ));
            }
        }
        out.push(NameDef {
            canonical: k.clone(),
            positional: tool == "CompareSAMs" && k == "SAM_FILES",
            aliases,
            collection: def.collection,
            java_type: def.java_type.clone(),
            constant: def.constant.clone(),
            io: ctx.io.io(tool, k).cloned(),
        });
    }
    Ok(out)
}

fn str_list(v: &Value) -> Option<Vec<String>> {
    match v {
        Value::Array(items) => items
            .iter()
            .map(|x| match x {
                Value::Str(s) => Some(s.clone()),
                _ => None,
            })
            .collect(),
        _ => None,
    }
}

fn nonempty_unique(key: &str, v: Vec<String>) -> Result<Vec<String>, String> {
    if v.is_empty() {
        return Err(format!("{key} must not be empty"));
    }
    unique(key, v)
}

fn unique(key: &str, v: Vec<String>) -> Result<Vec<String>, String> {
    for (i, a) in v.iter().enumerate() {
        if v[..i].contains(a) {
            return Err(format!("{key} lists {a:?} twice"));
        }
    }
    Ok(v)
}

/// The `-D` properties a rule may admit, each with the reason it was reviewed
/// for (L98); any other goes to stock. No `samjdk.*` property is here. HTSJDK's
/// `Defaults` reads them, and each one changes more than a native command
/// follows: `compression_level` also becomes the default of Picard's
/// COMPRESSION_LEVEL, which stock prints with the command line and writes into
/// headers; `use_async_io_*` moves reading, writing and messages to other
/// threads; `reference_fasta` is an input the preflight cannot see;
/// `custom_reader` loads a class; `create_index` and `create_md5` make files.
pub const PROPERTIES: [(&str, &str); 5] = [
    ("user.language", "part of the default locale"),
    ("user.country", "part of the default locale"),
    ("user.region", "part of the default locale"),
    ("user.variant", "part of the default locale"),
    ("user.timezone", "the default time zone"),
];

/// True if a rule may admit this `-D` property.
pub fn property_allowed(name: &str) -> bool {
    PROPERTIES.iter().any(|(n, _)| *n == name)
}

fn parse_rule(t: &TomlTable, names: &[NameDef], needs: &[Check]) -> Result<Rule, String> {
    for (k, _) in t.entries() {
        if !RULE_KEYS.contains(&k.as_str()) {
            if k == "verified" || k == "eligible" {
                return Err(format!(
                    "a table never records its own approval: [rule.{k}] is not allowed \
                     (the records live in layout/verified.toml and layout/eligible.toml)"
                ));
            }
            return Err(format!("unknown key {k:?}"));
        }
    }
    let get_str = |k: &str| -> Result<String, String> {
        match t.get(k) {
            Some(Value::Str(s)) => Ok(s.clone()),
            Some(_) => Err(format!("{k} must be a string")),
            None => Err(format!("{k} is missing")),
        }
    };
    let get_list = |k: &str| -> Result<Option<Vec<String>>, String> {
        match t.get(k) {
            None => Ok(None),
            Some(v) => str_list(v)
                .map(Some)
                .ok_or_else(|| format!("{k} must be an array of strings")),
        }
    };
    let get_bool = |k: &str| -> Result<bool, String> {
        match t.get(k) {
            None => Ok(false),
            Some(Value::Bool(b)) => Ok(*b),
            Some(_) => Err(format!("{k} must be true or false")),
        }
    };
    let def = |key: &str, n: &str| -> Result<&NameDef, String> {
        names
            .iter()
            .find(|d| d.canonical == n)
            .ok_or_else(|| format!("{key}: {n:?} is not a canonical name in [names]"))
    };
    let sub = |k: &str| -> Result<Option<&TomlTable>, String> {
        match t.get(k) {
            None => Ok(None),
            Some(Value::Table(x)) => Ok(Some(x)),
            Some(_) => Err(format!("{k} must be a table [rule.{k}]")),
        }
    };

    let id = get_str("id")?;
    if !is_rule_id(&id) {
        return Err(format!(
            "id {id:?} must match [a-z0-9][a-z0-9._-]* (at most 64)"
        ));
    }
    let state = match get_str("state")?.as_str() {
        "implemented" => State::Implemented,
        "verified" => State::Verified,
        "eligible" => State::Eligible,
        s => {
            return Err(format!(
                "state {s:?} is not implemented, verified or eligible"
            ));
        }
    };
    let syntax = match get_str("syntax")?.as_str() {
        "modern" => Syntax::Modern,
        "legacy" => Syntax::Legacy,
        s => return Err(format!("syntax {s:?} is not modern or legacy")),
    };
    let mut jvm = Vec::new();
    for c in unique("jvm", get_list("jvm")?.unwrap_or_default())? {
        jvm.push(JvmClass::parse(&c).ok_or_else(|| {
            format!("jvm: {c:?} is not a JVM option class (heap, stack, gc, tmpdir)")
        })?);
    }
    let mut properties = Vec::new();
    if let Some(p) = sub("properties")? {
        for (k, v) in p.entries() {
            if !property_allowed(k) {
                return Err(format!(
                    "properties: -D{k} may never be admitted (it is not on the reviewed list)"
                ));
            }
            let vals =
                str_list(v).ok_or_else(|| format!("properties.{k} must be an array of strings"))?;
            properties.push((
                k.clone(),
                nonempty_unique(&format!("properties.{k}"), vals)?,
            ));
        }
    }
    let locale_mixed = get_bool("locale_mixed")?;
    let timezone_any = get_bool("timezone_any")?;
    let settings = |key: &str, what: &str| -> Result<(Vec<String>, bool), String> {
        let list = unique(key, get_list(key)?.unwrap_or_default())?;
        let unset = get_bool(&format!("{key}_unset"))?;
        if list.iter().any(|v| v == "unset") {
            return Err(format!(
                "{key}: the literal \"unset\" is a value, not absence; write {key}_unset = true"
            ));
        }
        if key == "timezone" && timezone_any {
            if !list.is_empty() {
                return Err("timezone_any cannot be combined with named TZ values".into());
            }
        } else if list.is_empty() && !unset {
            return Err(format!(
                "{key} is missing (list the verified {what} values, or {key}_unset = true)"
            ));
        }
        Ok((list, unset))
    };
    let (locale, locale_unset) = settings("locale", "locale")?;
    let (timezone, timezone_unset) = settings("timezone", "TZ")?;
    let require = unique("require", get_list("require")?.unwrap_or_default())?;
    let allow = unique("allow", get_list("allow")?.unwrap_or_default())?;
    for n in &require {
        def("require", n)?;
    }
    for n in &allow {
        def("allow", n)?;
        if require.contains(n) {
            return Err(format!("{n:?} is in both require and allow"));
        }
    }
    let mut count = Vec::new();
    if let Some(c) = sub("count")? {
        for (k, v) in c.entries() {
            let d = def("count", k)?;
            let (lo, hi) = match v {
                Value::Int(n) => (*n, *n),
                Value::Array(a) => match a.as_slice() {
                    [Value::Int(lo), Value::Int(hi)] => (*lo, *hi),
                    _ => return Err(format!("count.{k} must be n or [min, max]")),
                },
                _ => return Err(format!("count.{k} must be n or [min, max]")),
            };
            if lo < 0 || hi < lo || hi > i64::from(u32::MAX) {
                return Err(format!("count.{k}: need 0 <= min <= max"));
            }
            if hi > 1 && !d.collection {
                return Err(format!(
                    "count.{k}: {k} is not a collection argument, so it occurs at most once"
                ));
            }
            count.push((k.clone(), lo as u32, hi as u32));
        }
    }
    let mut range = Vec::new();
    if let Some(c) = sub("range")? {
        for (k, v) in c.entries() {
            let def = def("range", k)?;
            if def.java_type == "java.lang.Double" {
                if let Value::Array(items) = v
                    && let [Value::Str(lo), Value::Str(hi)] = items.as_slice()
                    && let (Some(a), Some(b)) = (decimal(lo), decimal(hi))
                    && a <= b
                {
                    range.push((k.clone(), Bounds::Decimal(lo.clone(), hi.clone())));
                    continue;
                }
                return Err(format!(
                    "range.{k} needs two ordered unsigned decimal strings"
                ));
            }
            let limit = match def.java_type.as_str() {
                "java.lang.Integer" => i64::from(i32::MAX),
                "java.lang.Long" => i64::MAX,
                _ => return Err(format!("range.{k} requires Integer, Long or Double")),
            };
            let (lo, hi) = match v {
                Value::Array(a) => match a.as_slice() {
                    [Value::Int(lo), Value::Int(hi)] if 0 <= *lo && lo <= hi && *hi <= limit => {
                        (*lo, *hi)
                    }
                    _ => return Err(format!("range.{k} needs 0 <= min <= max <= {limit}")),
                },
                _ => return Err(format!("range.{k} must be [min, max]")),
            };
            range.push((k.clone(), Bounds::Integer(lo, hi)));
        }
    }
    let mut values = Vec::new();
    if let Some(c) = sub("values")? {
        for (k, v) in c.entries() {
            def("values", k)?;
            if range.iter().any(|(n, _)| n == k) {
                return Err(format!("{k} appears in both range and values"));
            }
            let vals =
                str_list(v).ok_or_else(|| format!("values.{k} must be an array of strings"))?;
            values.push((k.clone(), nonempty_unique(&format!("values.{k}"), vals)?));
        }
    }
    let mut paths = Vec::new();
    if let Some(c) = sub("paths")? {
        for (k, v) in c.entries() {
            def("paths", k)?;
            let pats =
                str_list(v).ok_or_else(|| format!("paths.{k} must be an array of strings"))?;
            let pats = nonempty_unique(&format!("paths.{k}"), pats)?
                .iter()
                .map(|s| PathPattern::parse(s).map_err(|e| format!("paths.{k}: {e}")))
                .collect::<Result<Vec<_>, _>>()?;
            paths.push((k.clone(), pats));
        }
    }
    // Change list 2 (L57.3, L65.1): every admitted argument of a path type, or
    // named as an input or output, has a pattern.
    let admitted = require
        .iter()
        .chain(&allow)
        .chain(count.iter().map(|(n, _, _)| n))
        .chain(range.iter().map(|(n, _)| n))
        .chain(values.iter().map(|(n, _)| n));
    for n in admitted.chain(paths.iter().map(|(n, _)| n)) {
        let d = def("paths", n)?;
        if argschema::is_opaque_type(&d.java_type) {
            return Err(format!(
                "{n} has the type {}, and the native route can't compare its parsed value with \
                 the command line: no rule may admit it",
                d.java_type
            ));
        }
        if d.is_path() && !paths.iter().any(|(p, _)| p == n) {
            return Err(format!(
                "{n} is a path argument ({}) and the rule gives it no path pattern ([rule.paths])",
                d.java_type
            ));
        }
    }
    let mut defaults = Vec::new();
    if let Some(entries) = sub("defaults")? {
        for (k, v) in entries.entries() {
            let d = def("defaults", k)?;
            let Value::Str(value) = v else {
                return Err(format!("defaults.{k} must be a string"));
            };
            if !require.contains(k) || d.is_path() || paths.iter().any(|(n, _)| n == k) {
                return Err(format!("defaults.{k} needs a required non-path scalar"));
            }
            if d.constant.as_ref() != Some(value) {
                return Err(format!(
                    "defaults.{k} is not the reviewed constant for this tool"
                ));
            }
            defaults.push(Arg {
                name: k.clone(),
                value: value.clone(),
            });
        }
    }
    let preflight = get_list("preflight")?.unwrap_or_default();
    let preflight = Check::parse_list(preflight.iter().map(String::as_str))
        .map_err(|e| format!("preflight: {e}"))?;
    if let Some(c) = needs.iter().find(|c| !preflight.contains(c)) {
        return Err(format!(
            "the tool's stock routes need the preflight check {:?} (layout/io-args.tsv), and the \
             rule does not ask for it",
            c.as_str()
        ));
    }
    // L108: only the preflight can tell where a path with `..` leads
    for (n, _) in paths
        .iter()
        .filter(|(_, p)| p.contains(&PathPattern::Dotted))
    {
        let looked_at = def("paths", n)?.io.as_ref().is_some_and(|io| {
            let input = preflight
                .iter()
                .any(|c| matches!(c, Check::InputRegular | Check::InputCram));
            io.form == Form::Path
                && (io.input || io.output)
                && (!io.input || input)
                && (!io.output || preflight.contains(&Check::OutputRegular))
        });
        if !looked_at {
            return Err(format!(
                "paths.{n}: \"dotted\" is only for an input or output of form path that the \
                 rule's preflight looks at"
            ));
        }
    }
    Ok(Rule {
        id,
        state,
        syntax,
        jvm,
        properties,
        locale,
        locale_unset,
        locale_mixed,
        timezone_any,
        timezone,
        timezone_unset,
        require,
        allow,
        defaults,
        count,
        range,
        values,
        paths,
        preflight,
        envelope_sha256: String::new(),
        verification: None,
        eligibility: None,
    })
}

// ------------------------------------------------------------------ evaluation

/// A JVM option as the routing language sees it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum JvmOption {
    /// An option of a fixed class; the slot says which setting it makes
    /// (`Xmx`, `Xms`, `Xss`, `gc`, `tmpdir`), and the value is in bytes for
    /// sizes.
    Class(JvmClass, &'static str, u64),
    /// `-D<name>=<value>` with a property that rules may admit.
    Property(String, String),
}

fn size_bytes(s: &str) -> u64 {
    let (digits, unit) = s.split_at(s.len() - 1);
    let n: u64 = digits.parse().unwrap_or(0);
    n << match unit {
        "k" => 10,
        "m" => 20,
        _ => 30,
    }
}

/// Classifies one JVM option, or explains why no rule can admit it. Only the
/// exact forms listed in [`HEAP_SIZES`], [`STACK_SIZES`], [`GC_OPTIONS`], an
/// absolute plain `java.io.tmpdir` and the admissible `-D` properties are
/// recognised.
pub fn classify_jvm_option(opt: &OsStr) -> Result<JvmOption, String> {
    let s = opt
        .to_str()
        .ok_or_else(|| format!("JVM option {opt:?} is not UTF-8"))?;
    let off = || format!("JVM option {s} is not on the whitelist");
    for (prefix, slot) in [("-Xmx", "Xmx"), ("-Xms", "Xms")] {
        if let Some(x) = s.strip_prefix(prefix) {
            return if HEAP_SIZES.contains(&x) {
                Ok(JvmOption::Class(JvmClass::Heap, slot, size_bytes(x)))
            } else {
                Err(off())
            };
        }
    }
    if let Some(x) = s.strip_prefix("-Xss") {
        return if STACK_SIZES.contains(&x) {
            Ok(JvmOption::Class(JvmClass::Stack, "Xss", size_bytes(x)))
        } else {
            Err(off())
        };
    }
    if GC_OPTIONS.contains(&s) {
        return Ok(JvmOption::Class(JvmClass::Gc, "gc", 0));
    }
    if let Some(x) = s.strip_prefix("-Djava.io.tmpdir=") {
        return if x.starts_with('/') && is_plain_path(x, None) {
            Ok(JvmOption::Class(JvmClass::Tmpdir, "tmpdir", 0))
        } else {
            Err(off())
        };
    }
    if let Some(x) = s.strip_prefix("-D")
        && let Some((name, value)) = x.split_once('=')
        && property_allowed(name)
    {
        return Ok(JvmOption::Property(name.to_string(), value.to_string()));
    }
    Err(off())
}

/// Classifies the JVM options and refuses conflicting ones: one setting per
/// slot (each of -Xmx, -Xms, -Xss, the collector, the temporary directory and
/// each property at most once), and -Xms no larger than -Xmx.
pub fn classify_jvm_options(opts: &[OsString]) -> Result<Vec<JvmOption>, String> {
    let mut out: Vec<JvmOption> = Vec::new();
    for o in opts {
        let c = classify_jvm_option(o)?;
        let dup = out.iter().any(|x| match (x, &c) {
            (JvmOption::Class(_, a, _), JvmOption::Class(_, b, _)) => a == b,
            (JvmOption::Property(a, _), JvmOption::Property(b, _)) => a == b,
            _ => false,
        });
        if dup {
            return Err(format!(
                "JVM option {} sets what an earlier option already set",
                o.to_string_lossy()
            ));
        }
        out.push(c);
    }
    let size = |slot: &str| {
        out.iter().find_map(|x| match x {
            JvmOption::Class(_, s, n) if *s == slot => Some(*n),
            _ => None,
        })
    };
    if let (Some(ms), Some(mx)) = (size("Xms"), size("Xmx"))
        && ms > mx
    {
        return Err("JVM options: -Xms is larger than -Xmx".to_string());
    }
    Ok(out)
}

/// One argument occurrence: canonical name and value.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Arg {
    /// Canonical name.
    pub name: String,
    /// Value as typed.
    pub value: String,
}

/// Why Barclay would read a value as more than one literal value, if it would:
/// `null` (Barclay's reset value, in any case here) for any argument, and a
/// value ending in `.list` or `.args` (any case here) for a collection.
fn expansion(def: &NameDef, v: &str) -> Option<String> {
    if v.eq_ignore_ascii_case("null") {
        return Some(format!("{v}: Barclay reads \"null\" as no value"));
    }
    let lower = v.to_ascii_lowercase();
    if def.collection && EXPANSION_SUFFIXES.iter().any(|s| lower.ends_with(s)) {
        return Some(format!(
            "{v}: Barclay expands a .list or .args value of the collection argument {} from the file",
            def.canonical
        ));
    }
    None
}

/// True if a value of this argument may name a URI: `://` anywhere (a String
/// such as CollectMultipleMetrics EXTRA_ARGUMENT may embed one), a leading
/// `file:` in any case, and for a path any leading `scheme:` (RFC 3986: a
/// letter, then letters, digits, `+`, `-` and `.`; L65.2).
fn has_uri_scheme(def: &NameDef, v: &str) -> bool {
    let leading = v.split_once(':').is_some_and(|(s, _)| {
        s.bytes().next().is_some_and(|b| b.is_ascii_alphabetic())
            && s.bytes()
                .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'+' | b'-' | b'.'))
    });
    v.contains("://")
        || v.get(..5).is_some_and(|p| p.eq_ignore_ascii_case("file:"))
        || (def.is_path() && leading)
}

/// The weak grammar (PLAN-v2 2.4): all-modern (`--NAME value`, `-N value`) or
/// all-legacy (`NAME=value`), exact names from the table only, no value with a
/// control character (0x00-0x1F, 0x7F) or that Barclay would expand or reset,
/// no URI in a path or String argument, and a non-collection argument at most
/// once. CompareSAMs alone may have two leading file operands.
/// Returns the syntax (None for no arguments) and the occurrences, or why the
/// tokens are not recognised.
pub fn weak_grammar(
    args: &[OsString],
    names: &[NameDef],
) -> Result<(Option<Syntax>, Vec<Arg>), String> {
    let mut toks = Vec::with_capacity(args.len());
    for a in args {
        toks.push(
            a.to_str()
                .ok_or_else(|| format!("argument {a:?} is not UTF-8"))?,
        );
    }
    if toks.is_empty() && !names.iter().any(|d| d.positional) {
        return Ok((None, Vec::new()));
    }
    let long = |n: &str| names.iter().find(|d| !d.positional && d.canonical == n);
    let short = |n: &str| names.iter().find(|d| d.aliases.iter().any(|x| x == n));
    let looks_legacy = |t: &str| !t.starts_with('-') && t.contains('=');
    let mut out: Vec<Arg> = Vec::new();
    let mut push = |def: &NameDef, t: &str, v: &str| -> Result<(), String> {
        // Stock Picard throws before doWork on a line feed in its command line.
        // The value is not echoed: it would break the one-line reason.
        if v.bytes().any(|b| b.is_ascii_control()) {
            return Err(format!(
                "{}: a value with a control character is not recognised",
                def.canonical
            ));
        }
        if argschema::may_hold_path(&def.java_type) && has_uri_scheme(def, v) {
            return Err(format!(
                "{}={v}: a URI is never routed natively",
                def.canonical
            ));
        }
        // Before any check of one argument's own values, so that `null` is
        // refused for the same reason whatever the argument (route NULL).
        if let Some(why) = expansion(def, v) {
            return Err(format!("{t}: {why}"));
        }
        // Every other level fails in stock, or is read by rules of its own
        // (`05`, `+5`); a rule's `values` can narrow this, not widen it.
        if def.canonical == "COMPRESSION_LEVEL" && !matches!(v.as_bytes(), [b'0'..=b'9']) {
            return Err(format!(
                "COMPRESSION_LEVEL={v}: only one digit, 0 to 9, is recognised"
            ));
        }
        if !def.collection && out.iter().any(|a| a.name == def.canonical) {
            return Err(format!(
                "{t}: {} is not a collection argument and is given twice",
                def.canonical
            ));
        }
        out.push(Arg {
            name: def.canonical.clone(),
            value: v.to_string(),
        });
        Ok(())
    };
    // Only this reviewed pair. The first option selects the syntax.
    // Reuse every ordinary collection, path, control and URI restriction.
    let mut i = 0;
    if let Some(pair) = names.iter().find(|d| d.positional) {
        let [first, second, ..] = toks.as_slice() else {
            return Err("expected two leading positional inputs".into());
        };
        for &path in [first, second] {
            if path.is_empty() || path.starts_with(['-', '@']) || path.contains('=') {
                return Err("expected two plain positional inputs".into());
            }
            push(pair, path, path)?;
        }
        i = 2;
    }
    let syntax = if i == toks.len() || toks[i].starts_with('-') {
        while i < toks.len() {
            let t = toks[i];
            let def = if let Some(n) = t.strip_prefix("--") {
                if n.contains('=') {
                    return Err(format!("{t}: the --NAME=value form is not recognised"));
                }
                if !is_arg_name(n) {
                    return Err(format!("{t}: not an argument name"));
                }
                // Barclay also accepts the splitter's multi-letter aliases
                // after two dashes. Require the table's exact name binding.
                long(n)
                    .or_else(|| {
                        short(n).filter(|d| {
                            matches!(
                                (n, d.canonical.as_str()),
                                ("N_FILES", "SPLIT_TO_N_FILES")
                                    | ("N_READS", "SPLIT_TO_N_READS")
                                    | ("TOTAL_READS", "TOTAL_READS_IN_INPUT")
                            )
                        })
                    })
                    .ok_or_else(|| format!("{t}: not a long name in the table"))?
            } else if let Some(n) = t.strip_prefix('-') {
                if !is_arg_name(n) {
                    return Err(format!("{t}: not an argument name"));
                }
                short(n).ok_or_else(|| format!("{t}: not a short name in the table"))?
            } else if looks_legacy(t) {
                return Err(format!("{t}: mixed syntax"));
            } else {
                return Err(format!("{t}: a value without a name"));
            };
            let v = *toks
                .get(i + 1)
                .ok_or_else(|| format!("{t}: no value follows"))?;
            if v.starts_with('-') {
                return Err(format!(
                    "{t} {v}: a value that starts with '-' is not recognised"
                ));
            }
            if v.is_empty() {
                return Err(format!("{t}: an empty value is not recognised"));
            }
            if looks_legacy(v) {
                return Err(format!(
                    "{t} {v}: a value with '=' makes Picard see mixed syntax"
                ));
            }
            push(def, t, v)?;
            i += 2;
        }
        Syntax::Modern
    } else {
        for t in &toks[i..] {
            if t.starts_with('-') {
                return Err(format!("{t}: mixed syntax"));
            }
            let (n, v) = t
                .split_once('=')
                .ok_or_else(|| format!("{t}: not NAME=value"))?;
            if !is_arg_name(n) {
                return Err(format!("{t}: not an argument name"));
            }
            let def = long(n)
                .or_else(|| short(n))
                .ok_or_else(|| format!("{t}: {n} is not a name in the table"))?;
            if v.starts_with('-') {
                return Err(format!(
                    "{t}: a value that starts with '-' is not recognised"
                ));
            }
            if v.is_empty() {
                return Err(format!("{t}: an empty value is not recognised"));
            }
            push(def, t, v)?;
        }
        Syntax::Legacy
    };
    Ok((Some(syntax), out))
}

/// An environment setting: absent, or set to a value. Absence is never
/// spelled as a value.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Setting {
    /// Not set (for the locale: no locale variable is set to a non-empty value).
    Absent,
    /// Set to this value.
    Value(String),
}

fn env_get<'a>(env: &'a [(OsString, OsString)], k: &str) -> Option<&'a OsString> {
    env.iter().rev().find(|(n, _)| n == k).map(|(_, v)| v)
}

fn nonempty<'a>(env: &'a [(OsString, OsString)], k: &str) -> Option<&'a OsString> {
    env_get(env, k).filter(|v| !v.is_empty())
}

/// The effective locale of an environment: `LC_ALL` if set and non-empty;
/// otherwise, if any other `LC_*` is set and non-empty, none (mixed, an
/// error); otherwise `LANG` if set and non-empty; otherwise absent.
pub fn effective_locale(env: &[(OsString, OsString)]) -> Result<Setting, String> {
    let utf8 = |v: &OsString| {
        v.to_str()
            .map(|s| Setting::Value(s.to_string()))
            .ok_or_else(|| "the locale environment is not UTF-8".to_string())
    };
    if let Some(v) = nonempty(env, "LC_ALL") {
        return utf8(v);
    }
    let other_lc = env.iter().any(|(n, v)| {
        n.to_str()
            .is_some_and(|n| n.starts_with("LC_") && n != "LC_ALL")
            && !v.is_empty()
    });
    if other_lc {
        return Err(
            "the locale environment is mixed (an LC_* other than LC_ALL is set)".to_string(),
        );
    }
    match nonempty(env, "LANG") {
        Some(v) => utf8(v),
        None => Ok(Setting::Absent),
    }
}

/// A mixed rule reviews every nonempty category, including LC_MESSAGES and
/// LC_TIME. C and POSIX are also safe in non-charset categories. A nonempty
/// LC_ALL overrides *all* categories. LANGUAGE selects translated messages
/// independently. Leave its exact bytes in the environment for Java and R.
fn rule_locale(rule: &Rule, env: &[(OsString, OsString)]) -> Result<Setting, String> {
    if !rule.locale_mixed {
        if env_get(env, "LANGUAGE").is_some() {
            return Err("environment variable \"LANGUAGE\" is set: the C library reads it".into());
        }
        return effective_locale(env);
    }
    if nonempty(env, "LC_ALL").is_some() {
        return effective_locale(env);
    }
    for (name, value) in env {
        if !value.is_empty() && (name == "LANG" || name.as_encoded_bytes().starts_with(b"LC_")) {
            let v = value
                .to_str()
                .ok_or("the locale environment is not UTF-8")?;
            if !matches!(v, "C" | "POSIX") && !rule.locale.iter().any(|x| x == v) {
                return Err(format!("locale {v:?} is not admitted for {name:?}"));
            }
        }
    }
    match nonempty(env, "LC_CTYPE").or_else(|| nonempty(env, "LANG")) {
        Some(v) => Ok(Setting::Value(v.to_string_lossy().into_owned())),
        None => Ok(Setting::Absent),
    }
}

/// Whether the launcher's preflight must establish the installed character
/// set. A missing *other* category can make even LC_CTYPE=C.UTF-8 fall back
/// to ASCII. A rule covering C already supports that fallback for ASCII
/// paths, except where we have relied on the built-in UTF-8 path guarantee.
pub(crate) fn needs_utf8_probe(rule: &Rule, env: &[(OsString, OsString)]) -> bool {
    if !rule.locale_mixed || (!jvm_charset_is_utf8(env) && rule.locale.iter().any(|l| l == "C")) {
        return false;
    }
    let external = |v: &OsString| {
        !v.is_empty() && !matches!(v.to_str(), Some("C" | "POSIX" | "C.UTF-8" | "C.utf8"))
    };
    if let Some(all) = nonempty(env, "LC_ALL") {
        return external(all);
    }
    env.iter().any(|(name, v)| {
        (name == "LANG" || name.as_encoded_bytes().starts_with(b"LC_")) && external(v)
    })
}

/// `TZ`: absent, or its exact value (the empty string is a value).
pub fn effective_timezone(env: &[(OsString, OsString)]) -> Result<Setting, String> {
    match env_get(env, "TZ") {
        None => Ok(Setting::Absent),
        Some(v) => v
            .to_str()
            .map(|s| Setting::Value(s.to_string()))
            .ok_or_else(|| "TZ is not UTF-8".to_string()),
    }
}

/// True if the JVM will decode its arguments as UTF-8, as far as can be
/// established before it starts: the effective `LC_CTYPE` (`LC_ALL`, else
/// `LC_CTYPE`, else `LANG`, each if non-empty) is one of [`UTF8_LOCALES`].
pub fn jvm_charset_is_utf8(env: &[(OsString, OsString)]) -> bool {
    let v = nonempty(env, "LC_ALL")
        .or_else(|| nonempty(env, "LC_CTYPE"))
        .or_else(|| nonempty(env, "LANG"));
    v.and_then(|v| v.to_str())
        .is_some_and(|v| UTF8_LOCALES.contains(&v))
}

/// The invocation as the routing language sees it.
pub struct Invocation<'a> {
    /// JVM options in order.
    pub jvm: &'a [OsString],
    /// Tool arguments (after the tool name).
    pub args: &'a [OsString],
    /// The environment.
    pub env: &'a [(OsString, OsString)],
    /// The working directory (for relative plain paths), if known.
    pub cwd: Option<&'a Path>,
}

/// Result of evaluating a table.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Evaluation {
    /// The first rule that matched, and the argument occurrences.
    Matched(Box<Rule>, Vec<Arg>),
    /// No rule matched, with the reason (global, or per rule).
    NoMatch(String),
}

/// What the global checks yield: the classified JVM options, the syntax and
/// the argument occurrences.
pub type Checked = (Vec<JvmOption>, Option<Syntax>, Vec<Arg>);

/// Checks that come before any rule: environment injection, the working
/// directory, the JVM-option whitelist and conflicts, the argument charset and
/// the weak grammar.
pub fn global_checks(inv: &Invocation<'_>, names: &[NameDef]) -> Result<Checked, String> {
    for (n, _) in inv.env {
        if let Some(reader) = stock_reader(n) {
            return Err(format!(
                "environment variable {n:?} is set: {reader} reads it"
            ));
        }
    }
    // A variable set twice is read differently by C (the first) and by
    // java.lang.System.getenv (the last); an empty name breaks stock Picard's
    // logging. No envelope covers either.
    for (i, (n, _)) in inv.env.iter().enumerate() {
        if n.is_empty() {
            return Err("the environment has a variable with an empty name".to_string());
        }
        if inv.env[..i].iter().any(|(m, _)| m == n) {
            return Err(format!(
                "environment variable {} is set more than once",
                n.to_string_lossy()
            ));
        }
    }
    if let Some(why) = cwd_refusal(inv.cwd, inv.env) {
        return Err(why.to_string());
    }
    let jvm = classify_jvm_options(inv.jvm)?;
    let non_ascii = inv
        .jvm
        .iter()
        .chain(inv.args)
        .any(|a| !a.as_encoded_bytes().is_ascii());
    if non_ascii && !jvm_charset_is_utf8(inv.env) {
        return Err(
            "an argument is not ASCII and the JVM's charset cannot be established as UTF-8 \
             before it starts (the effective LC_CTYPE is not C.UTF-8)"
                .to_string(),
        );
    }
    let (syntax, args) = weak_grammar(inv.args, names).map_err(|e| format!("weak grammar: {e}"))?;
    Ok((jvm, syntax, args))
}

/// Why `rule` does not admit the invocation, or None if it does.
pub fn rule_mismatch(
    rule: &Rule,
    jvm: &[JvmOption],
    syntax: Option<Syntax>,
    args: &[Arg],
    inv: &Invocation<'_>,
) -> Option<String> {
    if let Some(s) = syntax
        && s != rule.syntax
    {
        return Some(format!(
            "syntax is {}, the rule is {}",
            s.as_str(),
            rule.syntax.as_str()
        ));
    }
    for o in jvm {
        match o {
            JvmOption::Class(c, _, _) => {
                if !rule.jvm.contains(c) {
                    return Some(format!("JVM option class {} is not admitted", c.as_str()));
                }
            }
            JvmOption::Property(n, v) => match rule.properties.iter().find(|(p, _)| p == n) {
                None => return Some(format!("-D{n} is not admitted")),
                Some((_, vals)) if !vals.contains(v) => {
                    return Some(format!("-D{n}={v} is not an admitted value"));
                }
                Some(_) => {}
            },
        }
    }
    match rule_locale(rule, inv.env) {
        Ok(Setting::Value(l)) if rule.locale.contains(&l) => {}
        Ok(Setting::Value(l)) => return Some(format!("locale {l:?} is not admitted")),
        Ok(Setting::Absent) if rule.locale_unset => {}
        Ok(Setting::Absent) => {
            return Some("no locale is set, and the rule does not admit that".to_string());
        }
        Err(e) => return Some(e),
    }
    match effective_timezone(inv.env) {
        Ok(Setting::Value(z)) if rule.timezone_any || rule.timezone.contains(&z) => {}
        Ok(Setting::Value(z)) => return Some(format!("TZ {z:?} is not admitted")),
        Ok(Setting::Absent) if rule.timezone_unset => {}
        Ok(Setting::Absent) => {
            return Some("TZ is not set, and the rule does not admit that".to_string());
        }
        Err(e) => return Some(e),
    }
    for a in args {
        if !rule.admits(&a.name) {
            return Some(format!("argument {} is not admitted", a.name));
        }
    }
    // All occurrences are already canonical. An explicit value wins,
    // even if it is outside the rule. Never manufacture a parser token.
    let effective = || {
        args.iter().chain(
            rule.defaults
                .iter()
                .filter(|d| !args.iter().any(|a| a.name == d.name)),
        )
    };
    let n_of = |n: &str| effective().filter(|a| a.name == n).count();
    for n in &rule.require {
        if n_of(n) == 0 {
            return Some(format!("required argument {n} is absent"));
        }
    }
    for (n, lo, hi) in &rule.count {
        let c = n_of(n);
        if c < *lo as usize || c > *hi as usize {
            return Some(format!("{n} occurs {c} times, admitted {lo}..{hi}"));
        }
    }
    for (n, bounds) in &rule.range {
        for a in effective().filter(|a| &a.name == n) {
            if !bounds.contains(&a.value) {
                return Some(format!("{n}={} is outside the admitted range", a.value));
            }
        }
    }
    for (n, vals) in &rule.values {
        for a in effective().filter(|a| &a.name == n) {
            if !vals.contains(&a.value) {
                return Some(format!("{n}={} is not an admitted value", a.value));
            }
        }
    }
    for (n, pats) in &rule.paths {
        for a in args.iter().filter(|a| &a.name == n) {
            if !pats.iter().any(|p| p.matches(&a.value, inv.cwd)) {
                return Some(format!("{n}={} does not match its path patterns", a.value));
            }
        }
    }
    None
}

/// Evaluates a table: the first rule (in file order) whose state is at least
/// `min_state` and which admits the invocation by its tokens alone (the files
/// are [`crate::preflight::admit`]'s part).
pub fn evaluate(table: &Table, inv: &Invocation<'_>, min_state: State) -> Evaluation {
    let (jvm, syntax, args) = match global_checks(inv, &table.names) {
        Ok(x) => x,
        Err(e) => return Evaluation::NoMatch(e),
    };
    let mut why = Vec::new();
    for r in &table.rules {
        let has_state = match min_state {
            State::Implemented => true,
            State::Verified => r.is_verified(),
            State::Eligible => r.is_eligible(),
        };
        if !has_state {
            why.push(format!(
                "{}: state {} is below {}",
                r.id,
                r.state.as_str(),
                min_state.as_str()
            ));
            continue;
        }
        match rule_mismatch(r, &jvm, syntax, &args, inv) {
            None => return Evaluation::Matched(Box::new(r.clone()), args),
            Some(w) => why.push(format!("{}: {w}", r.id)),
        }
    }
    Evaluation::NoMatch(format!(
        "no rule admits the invocation ({})",
        why.join("; ")
    ))
}
