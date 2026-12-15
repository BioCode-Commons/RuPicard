//! The routing language (PLAN-v2 2.4): what a `routing/<Tool>.toml` table may
//! say, how the launcher reads it, and how it decides an invocation before any
//! JVM starts.
//!
//! A rule looks only at the tool name (the table's), the JVM options, the
//! environment, the argument tokens (a weak grammar over exact names) and the
//! syntax of path values. It never opens an input and never looks at the file
//! system. Whatever the weak grammar does not recognise is outside every rule.
//!
//! Table format (`schema = "rupicard-routing/1"`; unknown keys are errors):
//!
//! ```toml
//! schema = "rupicard-routing/1"
//! tool = "SortSam"                      # = the file name and a registry name
//!
//! [names]                               # the arguments the weak grammar knows:
//! INPUT = ["I"]                         # canonical (long) name = [short names]
//! OUTPUT = ["O"]
//! SORT_ORDER = ["SO"]
//!
//! [[rule]]
//! id = "coordinate-bam"                 # [a-z0-9][a-z0-9._-]*, unique in the table
//! state = "implemented"                 # implemented | verified | eligible
//! syntax = "modern"                     # modern | legacy
//! jvm = ["heap", "tmpdir"]              # JVM option classes: heap, stack, gc, tmpdir
//! locale = ["C.UTF-8"]                  # effective locale of the environment, or "unset"
//! timezone = ["UTC"]                    # TZ, or "unset"
//! require = ["INPUT", "OUTPUT"]         # must be present
//! allow = ["SORT_ORDER"]                # may be present
//! [rule.properties]                     # -D<name>=<value> admitted, with their values
//! "samjdk.compression_level" = ["1", "5"]
//! [rule.count]                          # occurrences: n, or [min, max]
//! INPUT = 1
//! [rule.values]                         # literal values (every occurrence)
//! SORT_ORDER = ["coordinate"]
//! [rule.paths]                          # path syntax (every occurrence matches one)
//! INPUT = ["suffix:.bam", "special:/dev/stdin"]   # plain | suffix:S | scheme:S | special:/dev/...
//! [rule.verified]                       # required for verified and eligible; set by the lead
//! report_sha256 = "<64 hex>"
//! commit = "<40 hex>"
//! review = "reviews/<slug>/..."
//! [rule.eligible]                       # required for eligible; set by the user only
//! by = "user"
//! decision = "<reference to the user's decision>"
//! ```
//!
//! The arguments a rule admits are `require`, `allow` and the keys of `count`,
//! `values` and `paths`. Any other argument present means the rule does not
//! match: an envelope is a closed set.
//!
//! A state is never inferred: a rule is verified only if it says
//! `state = "verified"` (or `"eligible"`) and carries a well-formed verification
//! record; eligible only if it says `"eligible"` and carries the user's record.
//! A table that claims more than it records is refused as a whole.

use std::ffi::{OsStr, OsString};

use crate::sha256;
use crate::toml_subset::{self, Table as TomlTable, Value};

/// Schema tag of a routing table.
pub const SCHEMA: &str = "rupicard-routing/1";

/// Environment variables whose presence alone sends an invocation to stock.
pub const STOCK_ENV: [&str; 4] = [
    "JAVA_TOOL_OPTIONS",
    "_JAVA_OPTIONS",
    "JDK_JAVA_OPTIONS",
    "IN_GATKLITE_DOCKER",
];

/// Special paths a `special:` pattern may name.
pub const SPECIAL_PATHS: [&str; 4] = ["/dev/stdin", "/dev/stdout", "/dev/stderr", "/dev/null"];

/// The three recorded states (PLAN-v2 2.4, item 1). Ordered: each includes the one before.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum State {
    /// Merged; strict `rust` mode may run it; nothing is claimed.
    Implemented,
    /// Verified for this envelope (gate report, commit, review).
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
    /// `-Xmx<size>`, `-Xms<size>`.
    Heap,
    /// `-Xss<size>`.
    Stack,
    /// `-XX:+UseSerialGC`, `-XX:+UseParallelGC`, `-XX:+UseG1GC`.
    Gc,
    /// `-Djava.io.tmpdir=<path>`.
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
    /// No URI scheme and not under `/dev/` or `/proc/`.
    Plain,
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

    fn matches(&self, v: &str) -> bool {
        match self {
            PathPattern::Plain => is_plain_path(v),
            PathPattern::Suffix(x) => is_plain_path(v) && v.ends_with(x.as_str()),
            PathPattern::Scheme(x) => v
                .strip_prefix(x.as_str())
                .is_some_and(|rest| rest.starts_with("://")),
            PathPattern::Special(x) => v == x,
        }
    }
}

/// No URI scheme (`x:` before any `/`), not under `/dev/` or `/proc/`, not empty.
fn is_plain_path(v: &str) -> bool {
    if v.is_empty() || v.starts_with("/dev/") || v.starts_with("/proc/") {
        return false;
    }
    let head = v.split('/').next().unwrap_or("");
    !head.contains(':')
}

/// The lead's verification record of a rule.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Verification {
    /// sha256 of the gate report.
    pub report_sha256: String,
    /// Trunk commit the gate ran on.
    pub commit: String,
    /// The Astra review.
    pub review: String,
}

/// The user's eligibility record of a rule.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Eligibility {
    /// Reference to the user's decision.
    pub decision: String,
}

/// One rule: an envelope and its state.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Rule {
    /// Unique id within the table.
    pub id: String,
    /// Recorded state.
    pub state: State,
    /// Argument syntax.
    pub syntax: Syntax,
    /// Admitted JVM option classes.
    pub jvm: Vec<JvmClass>,
    /// Admitted `-D` properties and their values.
    pub properties: Vec<(String, Vec<String>)>,
    /// Admitted effective locales ("unset" for none).
    pub locale: Vec<String>,
    /// Admitted `TZ` values ("unset" for none).
    pub timezone: Vec<String>,
    /// Arguments that must be present.
    pub require: Vec<String>,
    /// Arguments that may be present.
    pub allow: Vec<String>,
    /// Occurrence counts: name, min, max.
    pub count: Vec<(String, u32, u32)>,
    /// Literal values.
    pub values: Vec<(String, Vec<String>)>,
    /// Path syntax.
    pub paths: Vec<(String, Vec<PathPattern>)>,
    /// Present iff the state is verified or eligible.
    pub verification: Option<Verification>,
    /// Present iff the state is eligible.
    pub eligibility: Option<Eligibility>,
}

impl Rule {
    /// True if the rule records verification.
    pub fn is_verified(&self) -> bool {
        self.state >= State::Verified && self.verification.is_some()
    }

    /// True if the rule records the user's eligibility.
    pub fn is_eligible(&self) -> bool {
        self.state == State::Eligible && self.verification.is_some() && self.eligibility.is_some()
    }

    fn admits(&self, name: &str) -> bool {
        self.require.iter().any(|n| n == name)
            || self.allow.iter().any(|n| n == name)
            || self.count.iter().any(|(n, _, _)| n == name)
            || self.values.iter().any(|(n, _)| n == name)
            || self.paths.iter().any(|(n, _)| n == name)
    }
}

/// A parsed routing table.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Table {
    /// The tool.
    pub tool: String,
    /// Canonical names and their short names.
    pub names: Vec<(String, Vec<String>)>,
    /// Rules in file order.
    pub rules: Vec<Rule>,
    /// sha256 of the table file's bytes.
    pub sha256: String,
}

const TABLE_KEYS: [&str; 4] = ["schema", "tool", "names", "rule"];
const RULE_KEYS: [&str; 14] = [
    "id",
    "state",
    "syntax",
    "jvm",
    "properties",
    "locale",
    "timezone",
    "require",
    "allow",
    "count",
    "values",
    "paths",
    "verified",
    "eligible",
];

/// Parses and validates a table. `tool` is the name the file is for (its
/// stem); `registry` lists every registered tool name.
pub fn parse_table(bytes: &[u8], tool: &str, registry: &[&str]) -> Result<Table, String> {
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
    if !registry.contains(&tool) {
        return Err(format!("{tool:?} is not a registered tool"));
    }
    let names = parse_names(doc.get("names"))?;
    let rules_v = match doc.get("rule") {
        Some(Value::TableArray(list)) => list,
        Some(_) => return Err("rule must be written as [[rule]] tables".to_string()),
        None => return Err("the table has no [[rule]]".to_string()),
    };
    let mut rules: Vec<Rule> = Vec::new();
    for (i, t) in rules_v.iter().enumerate() {
        let r = parse_rule(t, &names).map_err(|e| format!("rule {}: {e}", i + 1))?;
        if rules.iter().any(|x| x.id == r.id) {
            return Err(format!("rule {}: duplicate id {:?}", i + 1, r.id));
        }
        rules.push(r);
    }
    Ok(Table {
        tool: table_tool,
        names,
        rules,
        sha256: sha256::hex_of(bytes),
    })
}

fn is_arg_name(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_')
}

fn parse_names(v: Option<&Value>) -> Result<Vec<(String, Vec<String>)>, String> {
    let t = match v {
        None => return Ok(Vec::new()),
        Some(Value::Table(t)) => t,
        Some(_) => return Err("names must be a table".to_string()),
    };
    let mut out: Vec<(String, Vec<String>)> = Vec::new();
    let mut seen: Vec<String> = Vec::new();
    for (k, v) in t.entries() {
        let aliases =
            str_list(v).ok_or_else(|| format!("names.{k} must be an array of strings"))?;
        for n in std::iter::once(k).chain(aliases.iter()) {
            if !is_arg_name(n) {
                return Err(format!("names.{k}: {n:?} is not an argument name"));
            }
            if n.eq_ignore_ascii_case("arguments_file") {
                return Err(format!(
                    "names.{k}: {n} is never recognised (--arguments_file goes to stock)"
                ));
            }
            if seen.iter().any(|s| s == n) {
                return Err(format!("names.{k}: {n:?} is named twice"));
            }
            seen.push(n.clone());
        }
        out.push((k.clone(), aliases));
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

fn is_hex(s: &str, n: usize) -> bool {
    s.len() == n
        && s.bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}

/// A `-D` property a rule may admit: the locale and time-zone properties and
/// listed `samjdk.*` properties. Never `picard.*` or anything else.
pub fn property_allowed(name: &str) -> bool {
    matches!(
        name,
        "user.language" | "user.country" | "user.region" | "user.variant" | "user.timezone"
    ) || name.strip_prefix("samjdk.").is_some_and(|rest| {
        !rest.is_empty() && rest.bytes().all(|b| b.is_ascii_lowercase() || b == b'_')
    })
}

fn parse_rule(t: &TomlTable, names: &[(String, Vec<String>)]) -> Result<Rule, String> {
    for (k, _) in t.entries() {
        if !RULE_KEYS.contains(&k.as_str()) {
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
    let canonical = |key: &str, n: &str| -> Result<(), String> {
        if names.iter().any(|(c, _)| c == n) {
            Ok(())
        } else {
            Err(format!("{key}: {n:?} is not a canonical name in [names]"))
        }
    };
    let sub = |k: &str| -> Result<Option<&TomlTable>, String> {
        match t.get(k) {
            None => Ok(None),
            Some(Value::Table(x)) => Ok(Some(x)),
            Some(_) => Err(format!("{k} must be a table [rule.{k}]")),
        }
    };

    let id = get_str("id")?;
    let id_ok = id
        .bytes()
        .next()
        .is_some_and(|b| b.is_ascii_lowercase() || b.is_ascii_digit())
        && id.len() <= 64
        && id.bytes().all(|b| {
            b.is_ascii_lowercase() || b.is_ascii_digit() || matches!(b, b'.' | b'_' | b'-')
        });
    if !id_ok {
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
                    "properties: -D{k} may never be admitted (only user.* locale and time-zone \
                     properties and samjdk.*)"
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
    let locale = nonempty_unique(
        "locale",
        get_list("locale")?.ok_or("locale is missing (list the verified locales, or \"unset\")")?,
    )?;
    let timezone = nonempty_unique(
        "timezone",
        get_list("timezone")?
            .ok_or("timezone is missing (list the verified TZ values, or \"unset\")")?,
    )?;
    let require = unique("require", get_list("require")?.unwrap_or_default())?;
    let allow = unique("allow", get_list("allow")?.unwrap_or_default())?;
    for n in &require {
        canonical("require", n)?;
    }
    for n in &allow {
        canonical("allow", n)?;
        if require.contains(n) {
            return Err(format!("{n:?} is in both require and allow"));
        }
    }
    let mut count = Vec::new();
    if let Some(c) = sub("count")? {
        for (k, v) in c.entries() {
            canonical("count", k)?;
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
            count.push((k.clone(), lo as u32, hi as u32));
        }
    }
    let mut values = Vec::new();
    if let Some(c) = sub("values")? {
        for (k, v) in c.entries() {
            canonical("values", k)?;
            let vals =
                str_list(v).ok_or_else(|| format!("values.{k} must be an array of strings"))?;
            values.push((k.clone(), nonempty_unique(&format!("values.{k}"), vals)?));
        }
    }
    let mut paths = Vec::new();
    if let Some(c) = sub("paths")? {
        for (k, v) in c.entries() {
            canonical("paths", k)?;
            let pats =
                str_list(v).ok_or_else(|| format!("paths.{k} must be an array of strings"))?;
            let pats = nonempty_unique(&format!("paths.{k}"), pats)?
                .iter()
                .map(|s| PathPattern::parse(s).map_err(|e| format!("paths.{k}: {e}")))
                .collect::<Result<Vec<_>, _>>()?;
            paths.push((k.clone(), pats));
        }
    }
    let verification = match sub("verified")? {
        None => None,
        Some(v) => {
            for (k, _) in v.entries() {
                if !["report_sha256", "commit", "review"].contains(&k.as_str()) {
                    return Err(format!("verified: unknown key {k:?}"));
                }
            }
            let s = |k: &str| match v.get(k) {
                Some(Value::Str(x)) => Ok(x.clone()),
                _ => Err(format!("verified.{k} must be a string")),
            };
            let rec = Verification {
                report_sha256: s("report_sha256")?,
                commit: s("commit")?,
                review: s("review")?,
            };
            if !is_hex(&rec.report_sha256, 64) {
                return Err("verified.report_sha256 must be 64 lowercase hex digits".to_string());
            }
            if !is_hex(&rec.commit, 40) {
                return Err("verified.commit must be 40 lowercase hex digits".to_string());
            }
            if rec.review.trim().is_empty() {
                return Err("verified.review must name the review".to_string());
            }
            Some(rec)
        }
    };
    let eligibility =
        match sub("eligible")? {
            None => None,
            Some(v) => {
                for (k, _) in v.entries() {
                    if !["by", "decision"].contains(&k.as_str()) {
                        return Err(format!("eligible: unknown key {k:?}"));
                    }
                }
                match v.get("by") {
                    Some(Value::Str(b)) if b == "user" => {}
                    _ => return Err(
                        "eligible.by must be \"user\": only the user marks an envelope eligible"
                            .to_string(),
                    ),
                }
                let decision = match v.get("decision") {
                    Some(Value::Str(d)) if !d.trim().is_empty() => d.clone(),
                    _ => return Err("eligible.decision must name the user's decision".to_string()),
                };
                Some(Eligibility { decision })
            }
        };
    // The recorded state and the records must agree exactly: nothing is inferred.
    match (state, verification.is_some(), eligibility.is_some()) {
        (State::Implemented, false, false) => {}
        (State::Verified, true, false) => {}
        (State::Eligible, true, true) => {}
        (State::Implemented, _, _) => {
            return Err(
                "state implemented must not carry a verified or eligible record".to_string(),
            );
        }
        (State::Verified, false, _) => {
            return Err("state verified needs a [rule.verified] record".to_string());
        }
        (State::Verified, true, true) => {
            return Err(
                "state verified must not carry an eligible record (state eligible does)"
                    .to_string(),
            );
        }
        (State::Eligible, false, _) => {
            return Err("state eligible needs a [rule.verified] record".to_string());
        }
        (State::Eligible, true, false) => {
            return Err("state eligible needs the user's [rule.eligible] record".to_string());
        }
    }
    Ok(Rule {
        id,
        state,
        syntax,
        jvm,
        properties,
        locale,
        timezone,
        require,
        allow,
        count,
        values,
        paths,
        verification,
        eligibility,
    })
}

// ------------------------------------------------------------------ evaluation

/// A JVM option as the routing language sees it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum JvmOption {
    /// An option of a fixed class.
    Class(JvmClass),
    /// `-D<name>=<value>` with a property that rules may admit.
    Property(String, String),
}

fn is_size(s: &str) -> bool {
    let digits = s.strip_suffix(['k', 'K', 'm', 'M', 'g', 'G']).unwrap_or(s);
    !digits.is_empty() && !digits.starts_with('0') && digits.bytes().all(|b| b.is_ascii_digit())
}

/// Classifies one JVM option, or explains why no rule can admit it.
pub fn classify_jvm_option(opt: &OsStr) -> Result<JvmOption, String> {
    let s = opt
        .to_str()
        .ok_or_else(|| format!("JVM option {opt:?} is not UTF-8"))?;
    let off = || format!("JVM option {s} is not on the whitelist");
    if let Some(x) = s.strip_prefix("-Xmx").or_else(|| s.strip_prefix("-Xms")) {
        return if is_size(x) {
            Ok(JvmOption::Class(JvmClass::Heap))
        } else {
            Err(off())
        };
    }
    if let Some(x) = s.strip_prefix("-Xss") {
        return if is_size(x) {
            Ok(JvmOption::Class(JvmClass::Stack))
        } else {
            Err(off())
        };
    }
    if matches!(
        s,
        "-XX:+UseSerialGC" | "-XX:+UseParallelGC" | "-XX:+UseG1GC"
    ) {
        return Ok(JvmOption::Class(JvmClass::Gc));
    }
    if let Some(x) = s.strip_prefix("-Djava.io.tmpdir=") {
        return if x.is_empty() {
            Err(off())
        } else {
            Ok(JvmOption::Class(JvmClass::Tmpdir))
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

/// One argument occurrence: canonical name and value.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Arg {
    /// Canonical name.
    pub name: String,
    /// Value as typed.
    pub value: String,
}

/// The weak grammar (PLAN-v2 2.4): all-modern (`--NAME value`, `-N value`) or
/// all-legacy (`NAME=value`), exact names from the table only. Returns the
/// syntax (None for no arguments) and the occurrences, or why the tokens are
/// not recognised.
pub fn weak_grammar(
    args: &[OsString],
    names: &[(String, Vec<String>)],
) -> Result<(Option<Syntax>, Vec<Arg>), String> {
    let mut toks = Vec::with_capacity(args.len());
    for a in args {
        toks.push(
            a.to_str()
                .ok_or_else(|| format!("argument {a:?} is not UTF-8"))?,
        );
    }
    if toks.is_empty() {
        return Ok((None, Vec::new()));
    }
    let long = |n: &str| names.iter().find(|(c, _)| c == n).map(|(c, _)| c.clone());
    let short = |n: &str| {
        names
            .iter()
            .find(|(_, a)| a.iter().any(|x| x == n))
            .map(|(c, _)| c.clone())
    };
    let looks_legacy = |t: &str| !t.starts_with('-') && t.contains('=');
    let mut out = Vec::new();
    if toks[0].starts_with('-') {
        let mut i = 0;
        while i < toks.len() {
            let t = toks[i];
            let canon = if let Some(n) = t.strip_prefix("--") {
                if n.contains('=') {
                    return Err(format!("{t}: the --NAME=value form is not recognised"));
                }
                if !is_arg_name(n) {
                    return Err(format!("{t}: not an argument name"));
                }
                long(n).ok_or_else(|| format!("{t}: not a long name in the table"))?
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
            out.push(Arg {
                name: canon,
                value: v.to_string(),
            });
            i += 2;
        }
        Ok((Some(Syntax::Modern), out))
    } else {
        for t in &toks {
            if t.starts_with('-') {
                return Err(format!("{t}: mixed syntax"));
            }
            let (n, v) = t
                .split_once('=')
                .ok_or_else(|| format!("{t}: not NAME=value"))?;
            if !is_arg_name(n) {
                return Err(format!("{t}: not an argument name"));
            }
            let canon = long(n)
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
            out.push(Arg {
                name: canon,
                value: v.to_string(),
            });
        }
        Ok((Some(Syntax::Legacy), out))
    }
}

/// The effective locale of an environment: `LC_ALL` if set and non-empty;
/// otherwise, if any other `LC_*` is set and non-empty, none (mixed); otherwise
/// `LANG` if set and non-empty; otherwise "unset".
pub fn effective_locale(env: &[(OsString, OsString)]) -> Option<String> {
    let get = |k: &str| {
        env.iter()
            .rev()
            .find(|(n, _)| n == k)
            .map(|(_, v)| v.clone())
            .filter(|v| !v.is_empty())
    };
    if let Some(v) = get("LC_ALL") {
        return v.into_string().ok();
    }
    let other_lc = env.iter().any(|(n, v)| {
        n.to_str()
            .is_some_and(|n| n.starts_with("LC_") && n != "LC_ALL")
            && !v.is_empty()
    });
    if other_lc {
        return None;
    }
    match get("LANG") {
        Some(v) => v.into_string().ok(),
        None => Some("unset".to_string()),
    }
}

/// `TZ`, or "unset".
pub fn effective_timezone(env: &[(OsString, OsString)]) -> Option<String> {
    match env.iter().rev().find(|(n, _)| n == "TZ") {
        None => Some("unset".to_string()),
        Some((_, v)) => v.clone().into_string().ok(),
    }
}

/// The invocation as the routing language sees it.
pub struct Invocation<'a> {
    /// JVM options in order.
    pub jvm: &'a [OsString],
    /// Tool arguments (after the tool name).
    pub args: &'a [OsString],
    /// The environment.
    pub env: &'a [(OsString, OsString)],
}

/// Result of evaluating a table.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Evaluation {
    /// The first rule that matched.
    Matched(Box<Rule>),
    /// No rule matched, with the reason (global, or per rule).
    NoMatch(String),
}

/// What the global checks yield: the classified JVM options, the syntax and
/// the argument occurrences.
pub type Checked = (Vec<JvmOption>, Option<Syntax>, Vec<Arg>);

/// Checks that come before any rule: environment injection, the JVM-option
/// whitelist and the weak grammar.
pub fn global_checks(
    inv: &Invocation<'_>,
    names: &[(String, Vec<String>)],
) -> Result<Checked, String> {
    for v in STOCK_ENV {
        if inv.env.iter().any(|(n, _)| n == v) {
            return Err(format!("environment variable {v} is set"));
        }
    }
    let mut jvm = Vec::new();
    for o in inv.jvm {
        jvm.push(classify_jvm_option(o)?);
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
    env: &[(OsString, OsString)],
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
            JvmOption::Class(c) => {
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
    match effective_locale(env) {
        Some(l) if rule.locale.contains(&l) => {}
        Some(l) => return Some(format!("locale {l:?} is not admitted")),
        None => return Some("the locale environment is mixed or not UTF-8".to_string()),
    }
    match effective_timezone(env) {
        Some(z) if rule.timezone.contains(&z) => {}
        Some(z) => return Some(format!("TZ {z:?} is not admitted")),
        None => return Some("TZ is not UTF-8".to_string()),
    }
    for a in args {
        if !rule.admits(&a.name) {
            return Some(format!("argument {} is not admitted", a.name));
        }
    }
    let n_of = |n: &str| args.iter().filter(|a| a.name == n).count();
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
    for (n, vals) in &rule.values {
        for a in args.iter().filter(|a| &a.name == n) {
            if !vals.contains(&a.value) {
                return Some(format!("{n}={} is not an admitted value", a.value));
            }
        }
    }
    for (n, pats) in &rule.paths {
        for a in args.iter().filter(|a| &a.name == n) {
            if !pats.iter().any(|p| p.matches(&a.value)) {
                return Some(format!("{n}={} does not match its path patterns", a.value));
            }
        }
    }
    None
}

/// Evaluates a table: the first rule (in file order) whose state is at least
/// `min_state` and which admits the invocation.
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
        match rule_mismatch(r, &jvm, syntax, &args, inv.env) {
            None => return Evaluation::Matched(Box::new(r.clone())),
            Some(w) => why.push(format!("{}: {w}", r.id)),
        }
    }
    Evaluation::NoMatch(format!(
        "no rule admits the invocation ({})",
        why.join("; ")
    ))
}
