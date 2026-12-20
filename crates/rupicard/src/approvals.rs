//! Verification and eligibility records (PLAN-v2 2.4, item 1; review M2).
//!
//! A routing table never records its own approval. A rule may *claim*
//! `state = "verified"` or `"eligible"`, and the claim holds only if an approval
//! file outside the table backs it for the rule's exact envelope:
//!
//! - `layout/verified.toml`, the lead's verification records (only the lead
//!   edits it);
//! - `layout/eligible.toml`, the user's eligibility decisions (only the user
//!   decides them; the lead commits them verbatim).
//!
//! Both are read from the checkout the launcher was built from, never from the
//! environment. A missing file means no record.
//!
//! Every record names the envelope by `envelope_sha256`, which
//! `routing::envelope_sha256` computes per rule (`rupicard-envelope/2`) from the
//! tool, the rule's own predicates and id (not its state), the `[names]` entries
//! the rule references and the pinned argument schema's rows of those names.
//! Any change to any of these gives another hash, so the record no longer backs
//! the claim and the table is refused until the claim is lowered or the record
//! renewed. Editing another rule, or a name the rule does not reference, leaves
//! the hash alone. `rupicard-route envelope FILE RULE` prints the hash.
//!
//! ```toml
//! # layout/verified.toml
//! schema = "rupicard-verified/1"
//! [[verified]]
//! tool = "SortSam"
//! rule = "coord"
//! envelope_sha256 = "<64 hex>"   # rupicard-route envelope routing/SortSam.toml coord
//! report_sha256 = "<64 hex>"     # sha256 of the gate report that verified this envelope
//! commit = "<40 hex>"            # the trunk commit the gate ran on
//! review = "reviews/<file>.md"   # the Astra review, in the verify repository
//!
//! # layout/eligible.toml
//! schema = "rupicard-eligible/1"
//! [[eligible]]
//! tool = "SortSam"
//! rule = "coord"
//! envelope_sha256 = "<64 hex>"   # the same envelope
//! report_sha256 = "<64 hex>"     # the verification the decision is based on
//! by = "user"
//! decision = "<the user's decision: where and when it was given>"
//! ```
//!
//! An eligibility record needs a verification record for the same tool, rule,
//! envelope and report; a duplicate record for one envelope is an error.

use std::path::{Path, PathBuf};

use crate::toml_subset::{self, Table, Value};

/// Schema tag of `layout/verified.toml`.
pub const VERIFIED_SCHEMA: &str = "rupicard-verified/1";
/// Schema tag of `layout/eligible.toml`.
pub const ELIGIBLE_SCHEMA: &str = "rupicard-eligible/1";

/// The lead's verification record of one envelope.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Verified {
    /// The tool.
    pub tool: String,
    /// The rule id.
    pub rule: String,
    /// The envelope it verifies.
    pub envelope_sha256: String,
    /// sha256 of the gate report.
    pub report_sha256: String,
    /// Trunk commit the gate ran on.
    pub commit: String,
    /// The Astra review.
    pub review: String,
}

/// The user's eligibility decision for one envelope.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Eligible {
    /// The tool.
    pub tool: String,
    /// The rule id.
    pub rule: String,
    /// The envelope it makes eligible.
    pub envelope_sha256: String,
    /// The verification it is based on.
    pub report_sha256: String,
    /// The user's decision.
    pub decision: String,
}

/// Every approval record.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Approvals {
    /// Verification records.
    pub verified: Vec<Verified>,
    /// Eligibility records.
    pub eligible: Vec<Eligible>,
}

/// Directory of the approval files in the checkout this binary was built from.
pub fn approvals_dir() -> PathBuf {
    crate::pins::checkout_root().join("layout")
}

fn is_hex(s: &str, n: usize) -> bool {
    s.len() == n
        && s.bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}

fn records<'a>(doc: &'a Table, schema: &str, key: &str) -> Result<&'a [Table], String> {
    for (k, _) in doc.entries() {
        if k != "schema" && k != key {
            return Err(format!("unknown key {k:?}"));
        }
    }
    match doc.get("schema") {
        Some(Value::Str(s)) if s == schema => {}
        _ => return Err(format!("schema must be {schema:?}")),
    }
    match doc.get(key) {
        None => Ok(&[]),
        Some(Value::TableArray(list)) => Ok(list),
        Some(_) => Err(format!("{key} must be written as [[{key}]] tables")),
    }
}

fn fields(t: &Table, keys: &[&str], where_: &str) -> Result<Vec<String>, String> {
    for (k, _) in t.entries() {
        if !keys.contains(&k.as_str()) {
            return Err(format!("{where_}: unknown key {k:?}"));
        }
    }
    keys.iter()
        .map(|k| match t.get(k) {
            Some(Value::Str(s)) => Ok(s.clone()),
            Some(_) => Err(format!("{where_}: {k} must be a string")),
            None => Err(format!("{where_}: {k} is missing")),
        })
        .collect()
}

fn check_common(f: &[String], where_: &str) -> Result<(), String> {
    if !crate::routing::is_rule_id(&f[1]) {
        return Err(format!("{where_}: rule {:?} is not a rule id", f[1]));
    }
    if f[0].is_empty() || !f[0].bytes().all(|b| b.is_ascii_alphanumeric()) {
        return Err(format!("{where_}: tool {:?} is not a tool name", f[0]));
    }
    if !is_hex(&f[2], 64) {
        return Err(format!(
            "{where_}: envelope_sha256 must be 64 lowercase hex digits"
        ));
    }
    if !is_hex(&f[3], 64) {
        return Err(format!(
            "{where_}: report_sha256 must be 64 lowercase hex digits"
        ));
    }
    Ok(())
}

/// A review reference: `reviews/<relative path>.md`, without `.` or `..`.
fn is_review_path(s: &str) -> bool {
    s.strip_prefix("reviews/").is_some_and(|rest| {
        rest.ends_with(".md")
            && rest.split('/').all(|c| {
                !c.is_empty()
                    && c != "."
                    && c != ".."
                    && c.bytes()
                        .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'.' | b'_' | b'-'))
            })
    })
}

impl Approvals {
    /// Parses `verified.toml` and `eligible.toml` (either may be absent).
    pub fn parse(verified: Option<&[u8]>, eligible: Option<&[u8]>) -> Result<Approvals, String> {
        let mut a = Approvals::default();
        if let Some(bytes) = verified {
            let doc = toml_subset::parse(bytes).map_err(|e| format!("verified.toml: {e}"))?;
            let list = records(&doc, VERIFIED_SCHEMA, "verified")
                .map_err(|e| format!("verified.toml: {e}"))?;
            for (i, t) in list.iter().enumerate() {
                let w = format!("verified.toml: record {}", i + 1);
                let f = fields(
                    t,
                    &[
                        "tool",
                        "rule",
                        "envelope_sha256",
                        "report_sha256",
                        "commit",
                        "review",
                    ],
                    &w,
                )?;
                check_common(&f, &w)?;
                if !is_hex(&f[4], 40) {
                    return Err(format!("{w}: commit must be 40 lowercase hex digits"));
                }
                if !is_review_path(&f[5]) {
                    return Err(format!(
                        "{w}: review must be a reviews/<file>.md path, not {:?}",
                        f[5]
                    ));
                }
                let r = Verified {
                    tool: f[0].clone(),
                    rule: f[1].clone(),
                    envelope_sha256: f[2].clone(),
                    report_sha256: f[3].clone(),
                    commit: f[4].clone(),
                    review: f[5].clone(),
                };
                if a.verified.iter().any(|x| {
                    x.tool == r.tool && x.rule == r.rule && x.envelope_sha256 == r.envelope_sha256
                }) {
                    return Err(format!(
                        "{w}: a second record for {} {} with this envelope",
                        r.tool, r.rule
                    ));
                }
                a.verified.push(r);
            }
        }
        if let Some(bytes) = eligible {
            let doc = toml_subset::parse(bytes).map_err(|e| format!("eligible.toml: {e}"))?;
            let list = records(&doc, ELIGIBLE_SCHEMA, "eligible")
                .map_err(|e| format!("eligible.toml: {e}"))?;
            for (i, t) in list.iter().enumerate() {
                let w = format!("eligible.toml: record {}", i + 1);
                let f = fields(
                    t,
                    &[
                        "tool",
                        "rule",
                        "envelope_sha256",
                        "report_sha256",
                        "by",
                        "decision",
                    ],
                    &w,
                )?;
                check_common(&f, &w)?;
                if f[4] != "user" {
                    return Err(format!(
                        "{w}: by must be \"user\": only the user marks an envelope eligible"
                    ));
                }
                if f[5].trim().is_empty() {
                    return Err(format!("{w}: decision must name the user's decision"));
                }
                let r = Eligible {
                    tool: f[0].clone(),
                    rule: f[1].clone(),
                    envelope_sha256: f[2].clone(),
                    report_sha256: f[3].clone(),
                    decision: f[5].clone(),
                };
                if a.verified_for(&r.tool, &r.rule, &r.envelope_sha256)
                    .is_none_or(|v| v.report_sha256 != r.report_sha256)
                {
                    return Err(format!(
                        "{w}: no verification record for {} {} with this envelope and report",
                        r.tool, r.rule
                    ));
                }
                if a.eligible.iter().any(|x| {
                    x.tool == r.tool && x.rule == r.rule && x.envelope_sha256 == r.envelope_sha256
                }) {
                    return Err(format!(
                        "{w}: a second record for {} {} with this envelope",
                        r.tool, r.rule
                    ));
                }
                a.eligible.push(r);
            }
        }
        Ok(a)
    }

    /// Reads `<dir>/verified.toml` and `<dir>/eligible.toml`.
    pub fn load_dir(dir: &Path) -> Result<Approvals, String> {
        let read = |name: &str| -> Result<Option<Vec<u8>>, String> {
            let p = dir.join(name);
            match std::fs::read(&p) {
                Ok(b) => Ok(Some(b)),
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(None),
                Err(e) => Err(format!("cannot read {}: {e}", p.display())),
            }
        };
        let v = read("verified.toml")?;
        let e = read("eligible.toml")?;
        Approvals::parse(v.as_deref(), e.as_deref()).map_err(|e| format!("{}: {e}", dir.display()))
    }

    /// The verification record of this exact envelope.
    pub fn verified_for(&self, tool: &str, rule: &str, envelope: &str) -> Option<&Verified> {
        self.verified
            .iter()
            .find(|v| v.tool == tool && v.rule == rule && v.envelope_sha256 == envelope)
    }

    /// The eligibility record of this exact envelope and verification.
    pub fn eligible_for(&self, v: &Verified) -> Option<&Eligible> {
        self.eligible.iter().find(|e| {
            e.tool == v.tool
                && e.rule == v.rule
                && e.envelope_sha256 == v.envelope_sha256
                && e.report_sha256 == v.report_sha256
        })
    }
}
