//! Provenance schema `rupicard-provenance/1` (PLAN-v2 2.1; the harness's
//! `provschema.py` is authoritative). The core writes the record to
//! `$RUPICARD_PROVENANCE_OUT` with the nonce from
//! `$RUPICARD_PROVENANCE_NONCE`: a "begin" record after the handshake, then
//! the "end" record, which replaces it atomically before the command ends.

use crate::launch::Artifact;
use crate::platform::Verified;
use crate::toml_subset::json_string;
use rupicard_boundary::batch::{Caps, Requested};
use rupicard_boundary::tally::{JavaTally, SourceCount, Tally};
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{self, Write};
use std::os::unix::fs::{FileExt, MetadataExt};
use std::path::{Path, PathBuf};

/// The schema tag.
pub const SCHEMA: &str = "rupicard-provenance/1";
/// Where the record goes.
pub const ENV_OUT: &str = "RUPICARD_PROVENANCE_OUT";
/// The run's nonce.
pub const ENV_NONCE: &str = "RUPICARD_PROVENANCE_NONCE";

/// Record phase.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Phase {
    /// Written after the handshake.
    Begin,
    /// Written before the command ends.
    End,
}

/// The route the record claims.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Route {
    /// The native runtime ran the command.
    Native,
    /// The native runtime failed (exit 70).
    InternalError,
}

/// A trace entry (the template's phases).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Trace {
    /// A phase without a value.
    Phase(&'static str),
    /// `dowork-returned` with the code.
    Returned(i32),
    /// `dowork-raised` with the class.
    Raised(String),
}

/// How the command ends.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Ending {
    /// `System.exit(code)`.
    Exit(i32),
    /// The original Throwable rethrown from `Boot.main`.
    Rethrow(String),
}

/// The tool the record is about.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ToolId {
    /// The name on the command line.
    pub name: String,
    /// Its stock class.
    pub class: String,
    /// The Rust entry symbol.
    pub entry: String,
    /// sha256 of `gen/registry.tsv`.
    pub registry_sha256: String,
}

/// A provenance record.
#[derive(Clone, Debug)]
pub struct Record {
    /// The nonce.
    pub nonce: String,
    /// Phase.
    pub phase: Phase,
    /// Route.
    pub route: Route,
    /// The tool.
    pub tool: ToolId,
    /// What the platform checks established (None if they failed).
    pub verified: Option<Verified>,
    /// sha256 of the tool arguments.
    pub argv_sha256: String,
    /// The routing rule and table hash (`-Drupicard.route`).
    pub routing: Option<(String, String)>,
    /// The template trace.
    pub trace: Vec<Trace>,
    /// The ending (absent in a begin record).
    pub ending: Option<Ending>,
    /// The batch caps.
    pub caps: Caps,
    /// The core's tally.
    pub tally: Tally,
    /// The Java dispatcher's tally (end record).
    pub java_tally: Option<JavaTally>,
}

fn key(k: &str, out: &mut String) {
    json_string(k, out);
    out.push(':');
}

fn artifact(k: &str, a: &Artifact, out: &mut String) {
    key(k, out);
    out.push_str("{\"path\":");
    json_string(&a.path.to_string_lossy(), out);
    out.push_str(",\"sha256\":");
    json_string(&a.sha256, out);
    out.push('}');
}

fn sources(s: &[SourceCount], out: &mut String) {
    out.push('[');
    for (i, c) in s.iter().enumerate() {
        if i > 0 {
            out.push(',');
        }
        out.push('{');
        key("kind", out);
        json_string(&c.kind, out);
        out.push_str(&format!(
            ",\"batches\":{},\"records\":{},\"largest\":{}}}",
            c.batches, c.records, c.largest
        ));
    }
    out.push(']');
}

fn services(calls: &BTreeMap<(u8, u8), u64>, out: &mut String) {
    out.push('{');
    for (i, ((s, o), n)) in calls.iter().enumerate() {
        if i > 0 {
            out.push(',');
        }
        out.push_str(&format!("\"{s}.{o}\":{n}"));
    }
    out.push('}');
}

impl Record {
    /// The record as one line of JSON.
    pub fn to_json(&self) -> String {
        let mut o = String::from("{");
        key("schema", &mut o);
        json_string(SCHEMA, &mut o);
        o.push(',');
        key("nonce", &mut o);
        json_string(&self.nonce, &mut o);
        if let Some(v) = &self.verified {
            o.push_str(&format!(
                ",\"pid\":{},\"start_ticks\":{}",
                v.pid, v.start_ticks
            ));
        }
        o.push_str(match self.phase {
            Phase::Begin => ",\"phase\":\"begin\"",
            Phase::End => ",\"phase\":\"end\"",
        });
        o.push_str(match self.route {
            Route::Native => ",\"route\":\"native\"",
            Route::InternalError => ",\"route\":\"internal-error\"",
        });
        o.push_str(",\"tool\":{");
        key("name", &mut o);
        json_string(&self.tool.name, &mut o);
        o.push(',');
        key("class", &mut o);
        json_string(&self.tool.class, &mut o);
        o.push(',');
        key("entry", &mut o);
        json_string(&self.tool.entry, &mut o);
        o.push(',');
        key("registry_sha256", &mut o);
        json_string(&self.tool.registry_sha256, &mut o);
        o.push('}');
        if let Some(v) = &self.verified {
            o.push_str(",\"artifacts\":{");
            let mut first = true;
            for (k, a) in [
                ("core_library", v.core.as_ref()),
                ("boot_jar", Some(&v.boot_jar)),
                ("pinned_jar", Some(&v.pinned_jar)),
                ("launcher", v.launcher.as_ref()),
            ] {
                if let Some(a) = a {
                    if !first {
                        o.push(',');
                    }
                    first = false;
                    artifact(k, a, &mut o);
                }
            }
            o.push(',');
            key("jvm_version", &mut o);
            json_string(&v.jvm_version, &mut o);
            o.push_str("},\"jvm\":{");
            key("main_class", &mut o);
            json_string(&v.main_class, &mut o);
            o.push_str(",\"input_arguments\":[");
            for (i, a) in v.input_arguments.iter().enumerate() {
                if i > 0 {
                    o.push(',');
                }
                json_string(a, &mut o);
            }
            o.push_str("]}");
        }
        o.push(',');
        key("argv_sha256", &mut o);
        json_string(&self.argv_sha256, &mut o);
        if let Some((rule, table)) = &self.routing {
            o.push_str(",\"routing\":{");
            key("rule", &mut o);
            json_string(rule, &mut o);
            o.push(',');
            key("table_sha256", &mut o);
            json_string(table, &mut o);
            o.push('}');
        }
        o.push_str(",\"trace\":[");
        for (i, t) in self.trace.iter().enumerate() {
            if i > 0 {
                o.push(',');
            }
            match t {
                Trace::Phase(p) => {
                    o.push_str("{\"phase\":");
                    json_string(p, &mut o);
                    o.push('}');
                }
                Trace::Returned(c) => {
                    o.push_str(&format!("{{\"phase\":\"dowork-returned\",\"code\":{c}}}"))
                }
                Trace::Raised(c) => {
                    o.push_str("{\"phase\":\"dowork-raised\",\"class\":");
                    json_string(c, &mut o);
                    o.push('}');
                }
            }
        }
        o.push(']');
        match &self.ending {
            None => {}
            Some(Ending::Exit(c)) => {
                o.push_str(&format!(",\"outcome\":{{\"kind\":\"exit\",\"code\":{c}}}"))
            }
            Some(Ending::Rethrow(c)) => {
                o.push_str(",\"outcome\":{\"kind\":\"rethrow\",\"class\":");
                json_string(c, &mut o);
                o.push('}');
            }
        }
        o.push_str(",\"batch\":{\"requested\":");
        match self.caps.requested {
            Requested::Default => o.push_str("\"default\",\"request_source\":\"default\""),
            Requested::Env(n) => o.push_str(&format!("{n},\"request_source\":\"env\"")),
        }
        o.push_str(&format!(
            ",\"effective_records\":{},\"effective_bytes\":{},\"sources\":",
            self.caps.records, self.caps.bytes
        ));
        sources(&self.tally.sources, &mut o);
        o.push_str("},\"services\":");
        services(&self.tally.calls, &mut o);
        if let Some(j) = &self.java_tally {
            o.push_str(",\"java_tally\":{\"sources\":");
            sources(&j.sources, &mut o);
            o.push_str(",\"services\":");
            services(&j.calls, &mut o);
            o.push_str(&format!(
                "}},\"retained\":{{\"peak_handles\":{},\"sessions_opened\":{},\"sessions_closed\":{}}}",
                j.peak_handles, self.tally.sessions_opened, self.tally.sessions_closed
            ));
        }
        o.push_str("}\n");
        o
    }
}

/// Publication of a first record, including a refusal, must itself be
/// exclusive. The harness accepts an open here but no link or unlink.
/// A short write fails the run and leaves an invalid record, never a tool.
pub(crate) fn create(path: &Path, data: &[u8]) -> io::Result<File> {
    let mut file = File::options()
        .read(true)
        .write(true)
        .create_new(true)
        .open(path)?;
    file.write_all(data)?;
    file.sync_all()?;
    Ok(file)
}

pub(crate) fn temporary(path: &Path) -> io::Result<PathBuf> {
    let name = path
        .file_name()
        .ok_or_else(|| io::Error::other("no file name"))?;
    let mut tmp = std::ffi::OsString::from(".");
    tmp.push(name);
    tmp.push(format!(".tmp.{}", std::process::id()));
    Ok(path.with_file_name(tmp))
}

/// Keep the descriptor open until the end so its inode cannot be reused.
pub(crate) struct Begin {
    file: File,
    path: PathBuf,
    data: String,
}

fn still_named(file: &File, path: &Path) -> io::Result<bool> {
    let held = file.metadata()?;
    let named = fs::symlink_metadata(path)?;
    Ok((held.dev(), held.ino()) == (named.dev(), named.ino()))
}

impl Begin {
    pub(crate) fn publish(path: &Path, rec: &Record) -> io::Result<Self> {
        let data = rec.to_json();
        let file = create(path, data.as_bytes())?;
        Ok(Self {
            file,
            path: path.to_owned(),
            data,
        })
    }

    /// A different directory entry (including a symlink to our inode) or
    /// changed contents are not our begin record. As for the tool's opens,
    /// this assumes no concurrent changes between the last check and use.
    pub(crate) fn finish(self, rec: &Record) -> io::Result<()> {
        let tmp = temporary(&self.path)?;
        let mut f = File::options().write(true).create_new(true).open(&tmp)?;
        let result = (|| {
            f.write_all(rec.to_json().as_bytes())?;
            f.sync_all()?;
            let mut current = vec![0; self.data.len()];
            self.file.read_exact_at(&mut current, 0)?;
            if current != self.data.as_bytes()
                || self.file.metadata()?.len() != self.data.len() as u64
                || !still_named(&f, &tmp)?
                || !still_named(&self.file, &self.path)?
            {
                return Err(io::Error::other("provenance record changed"));
            }
            fs::rename(&tmp, &self.path)
        })();
        if result.is_err() && still_named(&f, &tmp).unwrap_or(false) {
            let _ = fs::remove_file(&tmp);
        }
        result
    }
}

/// True for a nonce of 32 lowercase hex digits.
pub fn valid_nonce(n: &str) -> bool {
    n.len() == 32
        && n.bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}
