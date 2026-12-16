//! The preflight (L62.2): after the token rules admit an invocation, and
//! before any JVM starts or anything is written, the launcher looks at the
//! declared input and output files and leaves the invocation to stock when one
//! is of a kind that no native route covers, or when it cannot tell.
//!
//! Which arguments are inputs and outputs comes from [`crate::ioargs`]; which
//! checks run, from the rule (`preflight = [...]`), and a rule must ask for
//! every check its tool's stock routes need.
//!
//! - an input goes to stock if it cannot be opened, is not a regular file after
//!   links are followed, names a list of files (`.list`, `.args`, or an
//!   ending `IOUtil.unrollPaths` does not know), or, for `input-cram`, starts
//!   with the four bytes by which HTSJDK recognises CRAM
//!   (`SamStreams.isCRAMFile`). An empty file, or one shorter than that, is not
//!   CRAM for HTSJDK either;
//! - an output goes to stock if it exists and is not a regular file, if it is a
//!   dangling link, or on any error but "does not exist";
//! - both go to stock if any step of the path, links included, is `/dev`,
//!   `/proc` or `/sys` or below them, whatever it is redirected to;
//! - an input or output that has a default value and is not given goes to stock;
//! - so does any invocation where a step fails for any reason (`/proc` is not
//!   mounted, a directory cannot be searched).
//!
//! Nothing is created, written, locked or printed; the reason is only for
//! `--explain-route`, and stock reports every error itself. No stream is
//! touched: a path is first opened with `O_PATH`, which does not open the file
//! (opening a FIFO, even with `O_NONBLOCK`, would release a waiting writer and
//! then kill it with SIGPIPE), and only a regular file is then opened for
//! reading, through that same descriptor. So no other file can slip in between
//! the two. Four bytes are read, without updating the access time where the
//! user owns the file.
//!
//! Limits. The tool opens its files later, by name: a file replaced after this
//! check is not covered. Neither are files the tool finds beside an argument
//! (an index, a `.dict`).

use std::fs::{File, OpenOptions};
use std::io::{self, Read};
use std::os::fd::AsRawFd;
use std::os::unix::fs::{MetadataExt, OpenOptionsExt};
use std::path::{Component, Path, PathBuf};

use crate::ioargs::{Form, IoUse};
use crate::routing::{self, Arg, Evaluation, Invocation, Rule, State, Table};

/// `CramHeader.MAGIC`: what `SamStreams.isCRAMFile` compares the first bytes
/// with.
pub const CRAM_MAGIC: [u8; 4] = *b"CRAM";

// open(2) flags, the same on x86_64 and aarch64 Linux; std adds O_CLOEXEC.
const O_NONBLOCK: i32 = 0o4000;
const O_NOATIME: i32 = 0o1_000_000;
const O_PATH: i32 = 0o10_000_000;

/// A check a rule can ask for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Check {
    /// Every input opens and is a regular file.
    InputRegular,
    /// The same, and no input is CRAM.
    InputCram,
    /// Every output is absent or a regular file.
    OutputRegular,
}

impl Check {
    /// The name used in tables.
    pub fn as_str(self) -> &'static str {
        match self {
            Check::InputRegular => "input-regular",
            Check::InputCram => "input-cram",
            Check::OutputRegular => "output-regular",
        }
    }

    /// Reads a list of names without repetitions.
    pub fn parse_list<'a>(names: impl Iterator<Item = &'a str>) -> Result<Vec<Check>, String> {
        let mut out = Vec::new();
        for n in names {
            let c = match n {
                "input-regular" => Check::InputRegular,
                "input-cram" => Check::InputCram,
                "output-regular" => Check::OutputRegular,
                _ => {
                    return Err(format!(
                        "{n:?} is not a preflight check (input-regular, input-cram, output-regular)"
                    ));
                }
            };
            if out.contains(&c) {
                return Err(format!("preflight check {n:?} is listed twice"));
            }
            out.push(c);
        }
        Ok(out)
    }
}

/// Opens a path with `O_PATH`: links are followed, the file itself is not
/// opened.
fn locate(p: &Path) -> io::Result<File> {
    OpenOptions::new().read(true).custom_flags(O_PATH).open(p)
}

fn fd_path(f: &File) -> PathBuf {
    PathBuf::from(format!("/proc/self/fd/{}", f.as_raw_fd()))
}

/// Links followed before giving up, as the kernel does.
const MAX_LINKS: usize = 40;

fn unknown(e: io::Error) -> String {
    format!("cannot be examined: {e}")
}

/// Follows a path link by link and refuses it if any step is under `/dev`,
/// `/proc` or `/sys`: opening such a link would show only what it is redirected
/// to. Returns the path without links, or None if a step does not exist.
fn resolve(p: &Path, cwd: Option<&Path>) -> Result<Option<PathBuf>, String> {
    let absolute = match cwd {
        _ if p.is_absolute() => p.to_path_buf(),
        Some(d) if d.is_absolute() => d.join(p),
        _ => return Err("is relative to an unknown directory".to_string()),
    };
    let steps = |p: &Path| -> Vec<PathBuf> {
        p.components()
            .rev()
            .filter(|c| !matches!(c, Component::RootDir | Component::CurDir))
            .map(|c| PathBuf::from(c.as_os_str()))
            .collect()
    };
    let mut todo = steps(&absolute); // the next step is the last
    let mut at = PathBuf::from("/");
    let mut links = 0;
    while let Some(step) = todo.pop() {
        if step.as_os_str() == ".." {
            at.pop();
            continue;
        }
        let next = at.join(&step);
        if routing::SPECIAL_ROOTS.iter().any(|r| next.starts_with(r)) {
            return Err(format!("leads to {}", next.display()));
        }
        let m = match std::fs::symlink_metadata(&next) {
            Ok(m) => m,
            Err(e) if e.kind() == io::ErrorKind::NotFound => return Ok(None),
            Err(e) => return Err(unknown(e)),
        };
        if !m.is_symlink() {
            at = next;
            continue;
        }
        links += 1;
        if links > MAX_LINKS {
            return Err("has too many links".to_string());
        }
        let target = std::fs::read_link(&next).map_err(unknown)?;
        if target.is_absolute() {
            at = PathBuf::from("/");
        }
        todo.extend(steps(&target));
    }
    Ok(Some(at))
}

/// Refuses a located file unless it is a regular file and the one that
/// [`resolve`] found.
fn regular(f: &File, resolved: &Path) -> Result<(), String> {
    if !f.metadata().map_err(unknown)?.is_file() {
        return Err("is not a regular file".to_string());
    }
    if std::fs::read_link(fd_path(f)).map_err(unknown)? != resolved {
        return Err("changed while it was examined".to_string());
    }
    Ok(())
}

/// Opens a located regular file for reading, as that same file.
fn open_located(f: &File) -> Result<File, String> {
    let open = |flags: i32| {
        OpenOptions::new()
            .read(true)
            .custom_flags(O_NONBLOCK | flags)
            .open(fd_path(f))
    };
    // O_NOATIME is refused (EPERM) for a file of another user
    let r = match open(O_NOATIME) {
        Err(e) if e.kind() == io::ErrorKind::PermissionDenied => open(0),
        r => r,
    };
    let r = r.map_err(|e| format!("cannot be opened: {e}"))?;
    let (a, b) = match (f.metadata(), r.metadata()) {
        (Ok(a), Ok(b)) => (a, b),
        _ => return Err("cannot be examined".to_string()),
    };
    if !b.is_file() || (a.dev(), a.ino()) != (b.dev(), b.ino()) {
        return Err("changed while it was examined".to_string());
    }
    Ok(r)
}

/// Why an input of this path goes to stock, if it does.
pub fn check_input(p: &Path, cwd: Option<&Path>, cram: bool) -> Result<(), String> {
    let Some(resolved) = resolve(p, cwd)? else {
        return Err("does not exist".to_string());
    };
    let located = locate(p).map_err(unknown)?;
    regular(&located, &resolved)?;
    let f = open_located(&located)?;
    if cram {
        let mut head = Vec::with_capacity(CRAM_MAGIC.len());
        f.take(CRAM_MAGIC.len() as u64)
            .read_to_end(&mut head)
            .map_err(|e| format!("cannot be read: {e}"))?;
        if head == CRAM_MAGIC {
            return Err("is CRAM".to_string());
        }
    }
    Ok(())
}

/// Why an output of this path goes to stock, if it does.
pub fn check_output(p: &Path, cwd: Option<&Path>) -> Result<(), String> {
    if let Some(resolved) = resolve(p, cwd)? {
        return regular(&locate(p).map_err(unknown)?, &resolved);
    }
    match std::fs::symlink_metadata(p) {
        Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(()),
        Err(e) => Err(unknown(e)),
        Ok(_) => Err("is a link to nothing".to_string()),
    }
}

/// True if the tool reads this value as a list of files: it ends in `.list` or
/// `.args` (any case), or the argument is unrolled and no known ending fits.
fn is_list(v: &str, endings: &[String]) -> bool {
    let lower = v.to_ascii_lowercase();
    routing::EXPANSION_SUFFIXES
        .iter()
        .any(|s| lower.ends_with(s))
        || (!endings.is_empty() && !endings.iter().any(|e| v.ends_with(e.as_str())))
}

/// Runs the rule's checks on the invocation's files: why it goes to stock, if
/// it does.
pub fn run(table: &Table, rule: &Rule, args: &[Arg], cwd: Option<&Path>) -> Result<(), String> {
    let asked = |c: Check| rule.preflight.contains(&c);
    let cram = asked(Check::InputCram);
    let applies = |io: &IoUse| {
        (
            io.input && (cram || asked(Check::InputRegular)),
            io.output && asked(Check::OutputRegular),
        )
    };
    // Every look at a file is confirmed through /proc/self/fd.
    if !rule.preflight.is_empty() && !Path::new("/proc/self/fd").is_dir() {
        return Err("/proc is not available".to_string());
    }
    for (n, io) in &table.defaults {
        if applies(io) != (false, false)
            && io.form != Form::Tmp
            && !args.iter().any(|a| &a.name == n)
        {
            return Err(format!("{n} is not given and has a default"));
        }
    }
    for a in args {
        let def = table.names.iter().find(|d| d.canonical == a.name);
        let Some(io) = def.and_then(|d| d.io.as_ref()) else {
            continue;
        };
        let (input, output) = applies(io);
        let why = |e: String| format!("{}={} {e}", a.name, a.value);
        match io.form {
            Form::Derived if input || output => {
                return Err(why("stands for files the launcher cannot name".to_string()));
            }
            Form::Derived | Form::Tmp => continue,
            Form::Path => {}
        }
        let p = Path::new(&a.value);
        if input {
            if is_list(&a.value, &io.endings) {
                return Err(why("is read as a list of files".to_string()));
            }
            check_input(p, cwd, cram).map_err(why)?;
        }
        if output {
            check_output(p, cwd).map_err(why)?;
        }
    }
    Ok(())
}

/// The launcher's whole decision on one table: the token rules, then the
/// preflight of the rule that admits the invocation. A rule whose preflight
/// fails ends it: no later rule is tried.
pub fn admit(table: &Table, inv: &Invocation<'_>, min_state: State) -> Evaluation {
    match routing::evaluate(table, inv, min_state) {
        Evaluation::Matched(rule, args) => match run(table, &rule, &args, inv.cwd) {
            Ok(()) => Evaluation::Matched(rule, args),
            Err(e) => Evaluation::NoMatch(format!("preflight of rule {}: {e}", rule.id)),
        },
        no => no,
    }
}
