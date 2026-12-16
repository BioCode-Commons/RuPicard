//! Which arguments name input and output files (`layout/io-args.tsv`, a lead
//! input generated from the jar's code; L62.2, L65.1).
//!
//! The argument schema gives a type, not a purpose, and cannot tell a String
//! that Picard opens as a path from free text. This table says both, and which
//! preflight checks ([`crate::preflight`]) each tool's stock routes need.
//!
//! Format (tab separated; `#` starts a comment line; no empty cells; anything
//! else, and any duplicate, makes the whole file invalid):
//!
//! ```text
//! schema             rupicard-io-args/1
//! source_sha256      <the dump-args file: the one layout/args-schema.tsv was made from>
//! picard_jar_sha256  <the jar; must equal the pins>
//! routes_sha256      <the stock_routes.tsv it was generated from>
//! needs  <Tool>  <checks, comma separated, or ->
//! io     <Tool>  <long name>  <use>  <form>  <list endings, comma separated, or ->
//! ```
//!
//! - use: `in`, `out`, `in,out` or `none` (reviewed: the tool never opens it);
//! - form: `path` (the value is the file), `derived` (a prefix, a directory or
//!   text holding other paths: the launcher cannot name the files) or `tmp` (a
//!   directory for new temporary files);
//! - list endings: for an argument that goes through `IOUtil.unrollPaths`, the
//!   endings that are not read as a list of files.
//!
//! Every tool that may have a routing table needs a `needs` row, and each such
//! tool an `io` row for every path-typed argument that is not one of Barclay's
//! special ones.

use std::path::{Path, PathBuf};

use crate::argschema::{self, ArgSchema};
use crate::preflight::Check;
use crate::sha256;

/// Schema tag of the file.
pub const SCHEMA: &str = "rupicard-io-args/1";

/// What an argument's value is to the file system.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Form {
    /// The file itself.
    Path,
    /// The launcher cannot name the files from the value.
    Derived,
    /// A directory for new temporary files.
    Tmp,
}

/// How a tool uses one argument.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct IoUse {
    /// The tool reads the files.
    pub input: bool,
    /// The tool writes the files.
    pub output: bool,
    /// See [`Form`].
    pub form: Form,
    /// Endings that are not read as a list of files; empty if the argument is
    /// never unrolled.
    pub endings: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct Row {
    tool: String,
    long: String,
    io: IoUse,
    line: String,
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct Needs {
    tool: String,
    checks: Vec<Check>,
    line: String,
}

/// The parsed table.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct IoArgs {
    /// sha256 of the dump-args file it was generated from.
    pub source_sha256: String,
    /// sha256 of the jar.
    pub picard_jar_sha256: String,
    /// sha256 of the stock routes it was generated from.
    pub routes_sha256: String,
    needs: Vec<Needs>,
    rows: Vec<Row>,
}

/// Path of the table in the checkout this binary was built from.
pub fn io_args_path() -> PathBuf {
    crate::pins::checkout_root()
        .join("layout")
        .join("io-args.tsv")
}

fn parse_io(uses: &str, form: &str, endings: &str) -> Result<IoUse, String> {
    let (input, output) = match uses {
        "in" => (true, false),
        "out" => (false, true),
        "in,out" => (true, true),
        "none" => (false, false),
        _ => return Err(format!("use {uses:?} is not in, out, in,out or none")),
    };
    let form = match form {
        "path" => Form::Path,
        "derived" => Form::Derived,
        "tmp" => Form::Tmp,
        _ => return Err(format!("form {form:?} is not path, derived or tmp")),
    };
    let endings: Vec<String> = match endings {
        "-" => Vec::new(),
        e => e.split(',').map(str::to_string).collect(),
    };
    for (i, e) in endings.iter().enumerate() {
        let ok = e.len() > 1 && e.starts_with('.') && e.bytes().all(|b| b.is_ascii_graphic());
        if !ok || endings[..i].contains(e) {
            return Err(format!("bad list ending {e:?}"));
        }
    }
    if !input && !output && form != Form::Path {
        return Err("use none goes with form path".to_string());
    }
    if form == Form::Tmp && (input || !output) {
        return Err("form tmp goes with use out".to_string());
    }
    if !endings.is_empty() && !(input && form == Form::Path) {
        return Err("list endings go with an input of form path".to_string());
    }
    Ok(IoUse {
        input,
        output,
        form,
        endings,
    })
}

impl IoArgs {
    /// Reads the table and checks it against the argument schema.
    pub fn load(path: &Path, schema: &ArgSchema) -> Result<IoArgs, String> {
        let at = |e: String| format!("{}: {e}", path.display());
        let bytes =
            std::fs::read(path).map_err(|e| format!("cannot read {}: {e}", path.display()))?;
        let t = IoArgs::parse(&bytes).map_err(at)?;
        t.validate(schema).map_err(at)?;
        Ok(t)
    }

    /// Parses the document alone.
    pub fn parse(bytes: &[u8]) -> Result<IoArgs, String> {
        let text = std::str::from_utf8(bytes).map_err(|_| "not UTF-8".to_string())?;
        let mut head: [Option<String>; 4] = [None, None, None, None];
        let mut needs: Vec<Needs> = Vec::new();
        let mut rows: Vec<Row> = Vec::new();
        for (n, line) in text.split_terminator('\n').enumerate() {
            let at = |e: String| format!("line {}: {e}", n + 1);
            if line.starts_with('#') {
                continue;
            }
            let cells: Vec<&str> = line.split('\t').collect();
            if cells.iter().any(|c| c.is_empty()) {
                return Err(at("empty cell".to_string()));
            }
            let mut once = |i: usize, v: &str| {
                if head[i].is_some() {
                    return Err(at(format!("{} is given twice", cells[0])));
                }
                if i > 0 && !argschema::is_hex64(v) {
                    return Err(at(format!("{} must be 64 lowercase hex digits", cells[0])));
                }
                head[i] = Some(v.to_string());
                Ok(())
            };
            match cells.as_slice() {
                ["schema", v] => once(0, v)?,
                ["source_sha256", v] => once(1, v)?,
                ["picard_jar_sha256", v] => once(2, v)?,
                ["routes_sha256", v] => once(3, v)?,
                ["needs", tool, checks] => {
                    if needs.iter().any(|x| x.tool == *tool) {
                        return Err(at(format!("{tool} has two needs rows")));
                    }
                    let checks = match *checks {
                        "-" => Vec::new(),
                        c => Check::parse_list(c.split(',')).map_err(at)?,
                    };
                    needs.push(Needs {
                        tool: tool.to_string(),
                        checks,
                        line: line.to_string(),
                    });
                }
                ["io", tool, long, uses, form, endings] => {
                    if rows.iter().any(|x| x.tool == *tool && x.long == *long) {
                        return Err(at(format!("{tool} {long} has two io rows")));
                    }
                    rows.push(Row {
                        tool: tool.to_string(),
                        long: long.to_string(),
                        io: parse_io(uses, form, endings).map_err(at)?,
                        line: line.to_string(),
                    });
                }
                _ => return Err(at(format!("unexpected line {line:?}"))),
            }
        }
        let [schema, source, jar, routes] = head;
        if schema.as_deref() != Some(SCHEMA) {
            return Err(format!("schema must be {SCHEMA:?}"));
        }
        Ok(IoArgs {
            source_sha256: source.ok_or("source_sha256 is missing")?,
            picard_jar_sha256: jar.ok_or("picard_jar_sha256 is missing")?,
            routes_sha256: routes.ok_or("routes_sha256 is missing")?,
            needs,
            rows,
        })
    }

    /// Checks the table against the argument schema: same origin, only known
    /// tools and arguments that can hold a path, and no path-typed argument of
    /// a listed tool left out.
    pub fn validate(&self, schema: &ArgSchema) -> Result<(), String> {
        if self.source_sha256 != schema.source_sha256 {
            return Err(format!(
                "source_sha256 {} is not the argument schema's {}",
                self.source_sha256, schema.source_sha256
            ));
        }
        if self.picard_jar_sha256 != schema.picard_jar_sha256 {
            return Err(format!(
                "picard_jar_sha256 {} is not the argument schema's {}",
                self.picard_jar_sha256, schema.picard_jar_sha256
            ));
        }
        for r in &self.rows {
            if self.needs(&r.tool).is_none() {
                return Err(format!("{} has an io row and no needs row", r.tool));
            }
            let Some(d) = schema.arg(&r.tool, &r.long) else {
                return Err(format!(
                    "{} has no argument with the long name {}",
                    r.tool, r.long
                ));
            };
            if d.special || !argschema::may_hold_path(&d.java_type) {
                return Err(format!(
                    "{} {} ({}) cannot be an input or output",
                    r.tool, r.long, d.java_type
                ));
            }
        }
        for n in &self.needs {
            if !schema.has_tool(&n.tool) {
                return Err(format!("{} is not a tool of the pinned jar", n.tool));
            }
            for d in schema.tool(&n.tool) {
                if !d.special
                    && argschema::is_path_type(&d.java_type)
                    && self.io(&n.tool, &d.long).is_none()
                {
                    return Err(format!(
                        "{} {} ({}) has no io row",
                        n.tool, d.long, d.java_type
                    ));
                }
            }
        }
        Ok(())
    }

    /// The checks the tool's stock routes need, or None for a tool that the
    /// table does not cover.
    pub fn needs(&self, tool: &str) -> Option<&[Check]> {
        self.needs
            .iter()
            .find(|n| n.tool == tool)
            .map(|n| n.checks.as_slice())
    }

    /// How the tool uses the argument, if the table names it.
    pub fn io(&self, tool: &str, long: &str) -> Option<&IoUse> {
        self.rows
            .iter()
            .find(|r| r.tool == tool && r.long == long)
            .map(|r| &r.io)
    }

    /// Number of tools and of arguments.
    pub fn len(&self) -> (usize, usize) {
        (self.needs.len(), self.rows.len())
    }

    /// sha256 over the tool's `needs` row and the `io` rows of these arguments,
    /// as written (each row and a newline, in file order, `needs` first): the
    /// part of the table a rule's envelope depends on.
    pub fn rows_sha256(&self, tool: &str, longs: &[&str]) -> String {
        let mut h = sha256::Sha256::new();
        let needs = self.needs.iter().filter(|n| n.tool == tool);
        let rows = self
            .rows
            .iter()
            .filter(|r| r.tool == tool && longs.contains(&r.long.as_str()));
        for l in needs.map(|n| &n.line).chain(rows.map(|r| &r.line)) {
            h.update(l.as_bytes());
            h.update(b"\n");
        }
        h.hex()
    }
}
