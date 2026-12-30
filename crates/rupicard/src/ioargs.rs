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
//! schema             rupicard-io-args/3
//! source_sha256      <the dump-args file: the one layout/args-schema.tsv was made from>
//! picard_jar_sha256  <the jar; must equal the pins>
//! routes_sha256      <the stock_routes.tsv it was generated from>
//! needs  <Tool>  <checks, comma separated, or ->
//! io     <Tool>  <long name>  <use>  <form>  <list endings, comma separated, or ->
//! when   <Tool>  <argument>  absent|present|<values>  [<other values>  <fresh output>]
//! files  <Tool>  <argument>  <prefix arguments or ->  <suffixes>  <extension argument or ->
//! made   <Tool>  <output long name>  <input long name>  <directory>  <ending cut, or ->  <ending added>
//! ```
//!
//! - use: `in`, `out`, `in,out` or `none` (reviewed: the tool never opens it);
//! - form: what the value says about the files:
//!   - `path`: the file itself;
//!   - `beside`: the file itself, and the tool makes other files in its
//!     directory;
//!   - `dir`: the directory in which the tool makes files;
//!   - `prefix`: the start of one or more file names, directory included;
//!   - `name`: a String that becomes part of a file name, as it is or with
//!     characters other than letters and digits replaced by `_`, in a directory
//!     that another argument gives (so the tool needs a `dir` or `beside` row);
//!   - `tree`: an input run folder with a command-specific closed inventory;
//!   - `tmp`: a directory for new temporary files;
//!   - `derived`: only usable as a prefix described by a `files` row;
//!
//!   `beside`, `dir`, `prefix`, `name` and `tmp` go with use `out`;
//! - list endings: for an argument that goes through `IOUtil.unrollPaths`, the
//!   endings that are not read as a list of files.
//!
//! A `made` row names an output that the tool makes when its argument is not
//! given (L99): the last component of the input, without the ending cut if it
//! has it, and with the ending added, in the `input`'s directory or in the
//! `work`ing directory. A comma-separated list of cuts requires a match.
//!
//! Every `when` must hold. Presence refers to explicit occurrences. Value
//! lists apply to the canonical scalar or its reviewed schema constant. The
//! optional second list admits a mode that creates a whole tree, but only
//! under an absent output with an existing parent.
//!
//! `files` expands each occurrence of a derived prefix (prefix arguments
//! column `-`) into exact paths with the same role. For a path argument
//! it instead supplies its omitted value from the first given prefix in
//! the list. A trailing `+` on a suffix appends the optional String extension.
//! Lists use commas. No substitution, path separator or expansion in suffixes.
//!
//! Every tool that may have a routing table needs a `needs` row, and each such
//! tool an `io` row for every path-typed argument that is not one of Barclay's
//! special ones.

use std::collections::HashSet;
use std::path::{Path, PathBuf};

use crate::argschema::{self, ArgSchema};
use crate::preflight::Check;
use crate::sha256;

/// Schema tag of the file.
pub const SCHEMA: &str = "rupicard-io-args/3";

/// What an argument's value is to the file system.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Form {
    /// The file itself.
    Path,
    /// The file itself; the tool makes other files in the same directory.
    Beside,
    /// The directory in which the tool makes files.
    Dir,
    /// The start of one or more file names, directory included.
    Prefix,
    /// Part of a file name in a directory that another argument gives.
    Name,
    /// The launcher cannot tell where the files are.
    Derived,
    /// A bounded Illumina run tree, including position files.
    Tree,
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

/// Where a [`MadeOutput`] is put.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MadeIn {
    /// The directory of the input, as it is spelled.
    Input,
    /// The current directory.
    Work,
}

/// An output that the tool makes when its argument is not given.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MadeOutput {
    /// Long name of the output.
    pub output: String,
    /// Long name of the input that gives the name.
    pub input: String,
    /// Where it is put.
    pub directory: MadeIn,
    /// A single optional cut, or several alternatives requiring a match.
    pub cuts: Vec<String>,
    /// The ending added.
    pub add: String,
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct MadeRow {
    tool: String,
    made: MadeOutput,
    line: String,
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

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum Condition {
    Absent,
    Present,
    Values {
        allowed: Vec<String>,
        fresh: Option<(Vec<String>, String)>,
    },
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Files {
    pub target: String,
    pub sources: Vec<String>,
    pub suffixes: Vec<String>,
    pub extension: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct Extra<T> {
    tool: String,
    long: String,
    value: T,
    line: String,
}

fn distinct(list: &str) -> Result<Vec<String>, String> {
    let mut seen = HashSet::new();
    list.split(',')
        .map(|s| {
            if s.is_empty() || !s.bytes().all(|b| b.is_ascii_graphic()) || !seen.insert(s) {
                return Err(format!("bad or repeated item {s:?} in {list:?}"));
            }
            Ok(s.to_string())
        })
        .collect()
}

fn condition(word: &str, extra: &[&str]) -> Result<Condition, String> {
    match (word, extra) {
        ("absent", []) => Ok(Condition::Absent),
        ("present", []) => Ok(Condition::Present),
        ("absent" | "present", _) => Err("presence takes no other values".into()),
        _ => {
            let allowed = distinct(word)?;
            let fresh = match extra {
                [] => None,
                [other, output] => {
                    let values = distinct(other)?;
                    if values.iter().any(|v| allowed.contains(v)) {
                        return Err("overlapping when values".into());
                    }
                    Some((values, output.to_string()))
                }
                _ => return Err("expected values and a fresh output".into()),
            };
            Ok(Condition::Values { allowed, fresh })
        }
    }
}

fn files(target: &str, bases: &str, list: &str, ext: &str) -> Result<Files, String> {
    let sources = if bases == "-" {
        vec![]
    } else {
        distinct(bases)?
    };
    let suffixes = distinct(list)?;
    let extension = (ext != "-").then(|| ext.to_string());
    if extension.is_some() != suffixes.iter().any(|s| s.ends_with('+')) {
        return Err("extension needs a suffix ending in + and conversely".into());
    }
    for suffix in &suffixes {
        let stem = suffix.strip_suffix('+').unwrap_or(suffix);
        if !is_ending(stem) || stem.contains('+') {
            return Err(format!("bad suffix {suffix:?}"));
        }
    }
    Ok(Files {
        target: target.into(),
        sources,
        suffixes,
        extension,
    })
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
    made: Vec<MadeRow>,
    conditions: Vec<Extra<Condition>>,
    files: Vec<Extra<Files>>,
}

/// Path of the table in the checkout this binary was built from.
pub fn io_args_path() -> PathBuf {
    crate::paths::checkout_root()
        .join("layout")
        .join("io-args.tsv")
}

fn is_ending(e: &str) -> bool {
    e.len() > 1 && e.starts_with('.') && !e.contains('/') && e.bytes().all(|b| b.is_ascii_graphic())
}

fn parse_made(cells: [&str; 5]) -> Result<MadeOutput, String> {
    let [output, input, directory, cut, add] = cells;
    let directory = match directory {
        "input" => MadeIn::Input,
        "work" => MadeIn::Work,
        _ => return Err(format!("directory {directory:?} is not input or work")),
    };
    if !is_ending(add) {
        return Err(format!("bad ending {add:?}"));
    }
    let cuts = if cut == "-" { vec![] } else { distinct(cut)? };
    for (i, e) in cuts.iter().enumerate() {
        if !is_ending(e) || cuts[..i].iter().any(|c| c.ends_with(e) || e.ends_with(c)) {
            return Err(format!("bad ending {e:?}"));
        }
    }
    Ok(MadeOutput {
        output: output.to_string(),
        input: input.to_string(),
        directory,
        cuts,
        add: add.to_string(),
    })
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
        "beside" => Form::Beside,
        "dir" => Form::Dir,
        "prefix" => Form::Prefix,
        "name" => Form::Name,
        "derived" => Form::Derived,
        "tree" => Form::Tree,
        "tmp" => Form::Tmp,
        _ => {
            return Err(format!(
                "form {form:?} is not path, beside, dir, prefix, name, derived, tree or tmp"
            ));
        }
    };
    let endings: Vec<String> = match endings {
        "-" => Vec::new(),
        e => e.split(',').map(str::to_string).collect(),
    };
    for (i, e) in endings.iter().enumerate() {
        if !is_ending(e) || endings[..i].contains(e) {
            return Err(format!("bad list ending {e:?}"));
        }
    }
    if !input && !output && form != Form::Path {
        return Err("use none goes with form path".to_string());
    }
    if form == Form::Tree && (!input || output) {
        return Err("tree requires use in".into());
    }
    if !matches!(form, Form::Path | Form::Derived | Form::Tree) && (input || !output) {
        return Err("forms beside, dir, prefix, name and tmp go with use out".to_string());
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
        let mut made: Vec<MadeRow> = Vec::new();
        let mut conditions = Vec::new();
        let mut groups = Vec::new();
        // the rows so far: kind, tool, argument
        let mut seen: HashSet<(&str, &str, &str)> = HashSet::new();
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
                    if !seen.insert(("needs", tool, "")) {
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
                    if !seen.insert(("io", tool, long)) {
                        return Err(at(format!("{tool} {long} has two io rows")));
                    }
                    rows.push(Row {
                        tool: tool.to_string(),
                        long: long.to_string(),
                        io: parse_io(uses, form, endings).map_err(at)?,
                        line: line.to_string(),
                    });
                }
                ["when", tool, long, word, extra @ ..] => {
                    if !seen.insert(("when", tool, long)) {
                        return Err(at(format!("{tool} {long} has two when rows")));
                    }
                    conditions.push(Extra {
                        tool: tool.to_string(),
                        long: long.to_string(),
                        value: condition(word, extra).map_err(at)?,
                        line: line.to_string(),
                    });
                }
                ["files", tool, long, sources, suffixes, extension] => {
                    if !seen.insert(("files", tool, long)) {
                        return Err(at(format!("{tool} {long} has two files rows")));
                    }
                    groups.push(Extra {
                        tool: tool.to_string(),
                        long: long.to_string(),
                        value: files(long, sources, suffixes, extension).map_err(at)?,
                        line: line.to_string(),
                    });
                }
                ["made", tool, output, input, directory, cut, add] => {
                    if !seen.insert(("made", tool, output)) {
                        return Err(at(format!("{tool} {output} has two made rows")));
                    }
                    made.push(MadeRow {
                        tool: tool.to_string(),
                        made: parse_made([output, input, directory, cut, add]).map_err(at)?,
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
            made,
            conditions,
            files: groups,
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
            if r.io.form == Form::Tree
                && !matches!(
                    (r.tool.as_str(), r.long.as_str()),
                    ("CollectIlluminaLaneMetrics", "RUN_DIRECTORY")
                        | (
                            "CollectIlluminaBasecallingMetrics"
                                | "IlluminaBasecallsToSam"
                                | "IlluminaBasecallsToFastq",
                            "BARCODES_DIR" | "BASECALLS_DIR"
                        )
                        | (
                            "CheckIlluminaDirectory"
                                | "CollectHiSeqXPfFailMetrics"
                                | "ExtractIlluminaBarcodes",
                            "BASECALLS_DIR"
                        )
                )
            {
                return Err(format!("unsupported tree {} {}", r.tool, r.long));
            }
            if d.special || !argschema::may_hold_path(&d.java_type) {
                return Err(format!(
                    "{} {} ({}) cannot be an input or output",
                    r.tool, r.long, d.java_type
                ));
            }
        }
        for r in self.rows.iter().filter(|r| r.io.form == Form::Name) {
            let holds =
                |x: &&Row| x.tool == r.tool && matches!(x.io.form, Form::Dir | Form::Beside);
            if self.rows.iter().find(holds).is_none() {
                return Err(format!(
                    "{} {} is part of a file name and no argument gives the directory",
                    r.tool, r.long
                ));
            }
            if schema
                .arg(&r.tool, &r.long)
                .is_some_and(|d| argschema::is_path_type(&d.java_type))
            {
                return Err(format!("{} {} is not a String", r.tool, r.long));
            }
        }
        for r in &self.made {
            let path = |long: &str, input: bool| {
                self.io(&r.tool, long).is_some_and(|io| {
                    io.form == Form::Path && io.input == input && io.output != input
                })
            };
            let arg = |long: &str| schema.arg(&r.tool, long);
            let fits = path(&r.made.output, false)
                && path(&r.made.input, true)
                && arg(&r.made.output).is_some_and(|d| !d.has_default && !d.collection)
                && arg(&r.made.input).is_some_and(|d| !d.collection);
            if !fits {
                return Err(format!(
                    "{} {} cannot be made from {}: that takes an output without a default and an \
                     input, both of form path and single",
                    r.tool, r.made.output, r.made.input
                ));
            }
        }
        self.validate_extras(schema)?;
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

    fn validate_extras(&self, schema: &ArgSchema) -> Result<(), String> {
        for row in &self.conditions {
            let (t, n) = (&row.tool, &row.long);
            let Some(arg) = schema
                .arg(t, n)
                .filter(|a| !a.special && self.needs(t).is_some())
            else {
                return Err(format!("unknown when argument {t} {n}"));
            };
            if let Condition::Values { fresh, .. } = &row.value {
                if arg.collection || (arg.has_default && arg.constant.is_none()) {
                    return Err(format!(
                        "when {t} {n} needs a scalar with no unreviewed default"
                    ));
                }
                if let Some((_, out)) = fresh
                    && !(self
                        .io(t, out)
                        .is_some_and(|i| i.form == Form::Path && i.output && !i.input)
                        && schema
                            .arg(t, out)
                            .is_some_and(|a| !a.collection && !a.has_default)
                        && self
                            .needs(t)
                            .is_some_and(|c| c.contains(&Check::OutputRegular)))
                {
                    return Err(format!(
                        "when {t} {n} needs a single checked output for {out}"
                    ));
                }
            }
        }
        for row in &self.files {
            let (t, n, g) = (&row.tool, &row.long, &row.value);
            let bad = || format!("invalid files row for {t} {n}");
            let io = self.io(t, n).ok_or_else(bad)?;
            let checks = self.needs(t).ok_or_else(bad)?;
            let arg = schema.arg(t, n).ok_or_else(bad)?;
            if io.input == io.output
                || (io.input
                    && !checks
                        .iter()
                        .any(|c| matches!(c, Check::InputRegular | Check::InputCram)))
                || (io.output && !checks.contains(&Check::OutputRegular))
                || arg.has_default
                || self
                    .made
                    .iter()
                    .any(|m| m.tool == *t && m.made.output == *n)
            {
                return Err(bad());
            }
            if g.sources.is_empty() {
                if io.form != Form::Derived {
                    return Err(bad());
                }
            } else if io.form != Form::Path
                || g.suffixes.len() != 1
                || arg.collection
                || !g.sources.iter().all(|b| {
                    self.io(t, b).is_some_and(|i| {
                        i.form == Form::Derived
                            && (!io.input || i.input)
                            && (!io.output || i.output)
                    }) && schema
                        .arg(t, b)
                        .is_some_and(|a| !a.collection && !a.has_default)
                })
            {
                return Err(bad());
            }
            if let Some(ext) = &g.extension
                && (io.input
                    || self.io(t, ext).is_some()
                    || !schema.arg(t, ext).is_some_and(|a| {
                        !a.special
                            && !a.collection
                            && !a.has_default
                            && a.java_type == "java.lang.String"
                    }))
            {
                return Err(format!("files {t} {n} needs an optional String extension"));
            }
        }
        Ok(())
    }

    pub(crate) fn conditions(&self, tool: &str) -> impl Iterator<Item = (&str, &Condition)> {
        self.conditions
            .iter()
            .filter(move |r| r.tool == tool)
            .map(|r| (r.long.as_str(), &r.value))
    }

    pub(crate) fn groups(&self, tool: &str) -> impl Iterator<Item = &Files> {
        self.files
            .iter()
            .filter(move |r| r.tool == tool)
            .map(|r| &r.value)
    }

    /// Dependencies of the preflight even when the rule does not name them.
    pub(crate) fn dependencies(&self, tool: &str) -> Vec<&str> {
        let mut names = vec![];
        for (n, c) in self.conditions(tool) {
            names.push(n);
            if let Condition::Values {
                fresh: Some((_, out)),
                ..
            } = c
            {
                names.push(out);
            }
        }
        for g in self.groups(tool) {
            names.push(&g.target);
            names.extend(g.sources.iter().map(String::as_str));
            names.extend(g.extension.as_deref());
        }
        names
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

    /// The outputs the tool makes when their arguments are not given.
    pub fn made(&self, tool: &str) -> Vec<MadeOutput> {
        let of_tool = self.made.iter().filter(|r| r.tool == tool);
        of_tool.map(|r| r.made.clone()).collect()
    }

    /// Number of tools and of arguments.
    pub fn len(&self) -> (usize, usize) {
        (self.needs.len(), self.rows.len())
    }

    /// sha256 over the tool's `needs` row, the `io` rows of these arguments and
    /// the tool's `made` rows, as written (each row and a newline; each kind in
    /// file order): the part of the table a rule's envelope depends on.
    pub fn rows_sha256(&self, tool: &str, longs: &[&str]) -> String {
        let mut h = sha256::Sha256::new();
        let needs = self.needs.iter().filter(|n| n.tool == tool);
        let rows = self
            .rows
            .iter()
            .filter(|r| r.tool == tool && longs.contains(&r.long.as_str()));
        let made = self.made.iter().filter(|r| r.tool == tool);
        for l in needs
            .map(|n| &n.line)
            .chain(rows.map(|r| &r.line))
            .chain(made.map(|r| &r.line))
            .chain(
                self.conditions
                    .iter()
                    .filter(|r| r.tool == tool)
                    .map(|r| &r.line),
            )
            .chain(
                self.files
                    .iter()
                    .filter(|r| r.tool == tool)
                    .map(|r| &r.line),
            )
        {
            h.update(l.as_bytes());
            h.update(b"\n");
        }
        h.hex()
    }
}
