//! Retained routing preflight (L62.2), available as a library compatibility API.
//! After the token rules admit an invocation, it checks declared input and
//! output files before anything is written and refuses a route whose files
//! are unsupported or whose suitability cannot be established. References to
//! stock routes below describe the historical routing policy; this module
//! does not launch a JVM, and the native-only CLI does not dispatch through it.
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
//! - `reference-fasta-indexed` requires REFERENCE_SEQUENCE by its given
//!   spelling, a plain FASTA header and a nonempty <reference>.fai. The tag
//!   walkers also work without a dictionary. Both dictionary names are
//!   checked like any other companion when present.
//! - a file that HTSJDK finds by its name beside an input (L104: an index, a
//!   `.dict`; see [`companions`]) is an input too, if it exists: it must be a
//!   regular file, and no output may be the same file. It is looked for where
//!   the value points and, as `SamFiles.findIndex` does, where links end;
//! - an output goes to stock if it exists and is not a regular file, if it is a
//!   dangling link, or on any error but a missing last component;
//! - require enough file size and temporary storage for GKL extraction
//!   on an executable mount. A factory fallback can change stderr even
//!   when the records themselves are identical;
//! - before validation Picard creates the temporary directories and requests
//!   read and write permission for all on each one. Check every entry (or
//!   HTSJDK's default), even for a tool which needs no temporary files. Reject
//!   file names it could create and output directories it could open up;
//! - a file that stock may write beside an output under a name the launcher
//!   knows (L170: an index, a `.md5`; see [`written_beside`]) is an output too,
//!   whether or not the arguments ask for it: if it exists it must be a regular
//!   file, not a link to one, and it may not be the same file as any other;
//! - where the tool makes files whose names the launcher cannot know, it looks at
//!   their directory: it must exist and hold nothing but regular files and
//!   directories (no link, not even to a regular file), and at most
//!   [`MAX_ENTRIES`]. For a `prefix`, the entries that start like the files to
//!   be made must be regular files. A `name` must be one plain component, with
//!   the directory given by another argument;
//! - an output that is not given but made all the same (a `made` row, L99) is
//!   checked like a given one, under the name the tool gives it, and its
//!   directory like one in which the tool makes files;
//! - an output that is the same file as an input or as another output goes to
//!   stock (L94): a native command reads ahead, so it would see another input
//!   than stock does. Files are compared by device and inode after links, so
//!   other spellings, links and hard links count; two outputs that do not exist
//!   yet are compared by their directory and name. Where the tool makes files in
//!   a directory, no input and no other output may lie there under a name that a
//!   made file could have, and no two `name` values may look alike. Only one
//!   argument may give a place for such files, or one directory and one output
//!   that files are made beside. Two inputs
//!   may be one file. This needs no entry in
//!   the rule or the table: it holds for every rule that asks for any check;
//! - both go to stock if any step of the path, links included, is `/dev`,
//!   `/proc` or `/sys` or below them, whatever it is redirected to;
//! - an input or output that has a default value and is not given goes to stock;
//! - so does any invocation where a step fails for any reason (`/proc` is not
//!   mounted, a directory cannot be searched).
//!
//! Files that nobody names (L301), looked at for every rule, whatever it asks for:
//!
//! - an entry [`HOTSPOT_FILES`] in the working directory: the JVM warns about it
//!   on stderr;
//! - one of the [`CLOUD_FILES`] below the home directory: stock's cloud library
//!   reads them in every command. What they change depends on the content and on
//!   the machine (a stored login adds a warning on a Google Cloud machine, deep
//!   nesting ends stock), so that one exists is enough. The home directory is
//!   the JVM's `user.home`, which is not HOME: that of the user's row in
//!   `/etc/passwd` or, only if there is none, in the answer of `/usr/bin/getent`
//!   (its time is limited).
//!
//! Nothing is created, written, locked or printed; the reason is only for
//! `--explain-route`, and stock reports every error itself. No stream is
//! touched: a path is first opened with `O_PATH`, which does not open the file
//! (opening a FIFO, even with `O_NONBLOCK`, would release a waiting writer and
//! then kill it with SIGPIPE), and only a regular file is then opened for
//! reading, through that same descriptor. So no other file can slip in between
//! the two. The ordinary probe reads at most four bytes. A header rule
//! additionally retains each INPUT for a bounded child, requiring O_NOATIME.
//! The child runs only after the other checks, including record placement.
//!
//! Visible differences from running stock alone:
//!
//! - listing a directory can update the directory's own access time (the
//!   standard library cannot list one without);
//! - a file of another user that is read for a header check can get a new access
//!   time (`O_NOATIME` is the owner's right).
//!
//! Limits. The tool opens its files later, by name: a file replaced after this
//! check is not covered, nor is an entry made in a directory after it was
//! listed. Neither are other files a tool may find beside an argument: the
//! names are those of [`companions`].

use std::collections::{HashMap, HashSet};
use std::ffi::OsStr;
use std::fs::{File, OpenOptions};
use std::io::{self, Read};
use std::os::fd::AsRawFd;
use std::os::unix::fs::{MetadataExt, OpenOptionsExt};
use std::path::{Component, Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::mpsc;
use std::time::{Duration, Instant};

use crate::ioargs::{Condition, Form, IoUse, MadeIn, MadeOutput};
use crate::precheck;
use crate::routing::{self, Arg, Evaluation, Invocation, Rule, State, Table};

/// `CramHeader.MAGIC`: what `SamStreams.isCRAMFile` compares the first bytes
/// with.
pub const CRAM_MAGIC: [u8; 4] = *b"CRAM";

// open(2) flags, the same on x86_64 and aarch64 Linux; std adds O_CLOEXEC.
const O_NONBLOCK: i32 = 0o4000;
const O_NOATIME: i32 = 0o1_000_000;
const O_PATH: i32 = 0o10_000_000;

/// Most entries a directory may have: looking at more takes longer than the
/// native route saves.
pub const MAX_ENTRIES: usize = 100_000;

/// A check a rule can ask for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Check {
    /// Every input opens and is a regular file.
    InputRegular,
    /// The same, and no input is CRAM.
    InputCram,
    /// A local, plain FASTA reference with a nonempty index.
    ReferenceFastaIndexed,
    /// Every output is absent or a regular file, and a directory in which the
    /// tool makes files holds nothing else either.
    OutputRegular,
    /// Multiple INPUT readers must use a record comparator.
    MergeOrderSorted,
    /// One named library, distinct from the lazy unknown shard.
    OneLibrary,
    /// Require fresh sidecars and compatible headers for indexed BAM copies.
    IndexedBamOutput,
    /// Bounded Picard variant-calling detail and summary files.
    VariantMetrics,
    /// Check VCF magic, compression and final BGZF terminator in the child.
    Vcf,
}

impl Check {
    /// The name used in tables.
    pub fn as_str(self) -> &'static str {
        match self {
            Check::InputRegular => "input-regular",
            Check::InputCram => "input-cram",
            Check::ReferenceFastaIndexed => "reference-fasta-indexed",
            Check::OutputRegular => "output-regular",
            Check::MergeOrderSorted => "merge-order-sorted",
            Check::OneLibrary => "one-library",
            Check::IndexedBamOutput => "indexed-bam-output",
            Check::VariantMetrics => "variant-metrics",
            Check::Vcf => "vcf",
        }
    }

    /// Reads a list of names without repetitions.
    pub fn parse_list<'a>(names: impl Iterator<Item = &'a str>) -> Result<Vec<Check>, String> {
        let mut out = Vec::new();
        for n in names {
            let c = match n {
                "input-regular" => Check::InputRegular,
                "input-cram" => Check::InputCram,
                "reference-fasta-indexed" => Check::ReferenceFastaIndexed,
                "output-regular" => Check::OutputRegular,
                "merge-order-sorted" => Check::MergeOrderSorted,
                "one-library" => Check::OneLibrary,
                "indexed-bam-output" => Check::IndexedBamOutput,
                "variant-metrics" => Check::VariantMetrics,
                "vcf" => Check::Vcf,
                _ => {
                    return Err(format!(
                        "{n:?} is not a preflight check (input-regular, input-cram, output-regular, reference-fasta-indexed, merge-order-sorted, one-library, indexed-bam-output, variant-metrics, vcf)"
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

/// Follow links one component at a time. Ordinary shared-memory files
/// remain subject to the regular-file and file-identity checks below.
/// Return the path without links, or None if a step does not exist.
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
        // Permit the /dev component only on the way to /dev/shm. Check
        // again after every link and parent component, including escapes.
        let entering_shm =
            next == Path::new("/dev") && todo.last().is_some_and(|c| c == Path::new("shm"));
        if !entering_shm && routing::is_special_root(&next) {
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
fn open_located(f: &File, require_noatime: bool) -> Result<File, String> {
    let open = |flags: i32| {
        OpenOptions::new()
            .read(true)
            .custom_flags(O_NONBLOCK | flags)
            .open(fd_path(f))
    };
    // O_NOATIME is refused (EPERM) for a file of another user
    let r = match open(O_NOATIME) {
        Err(e) if !require_noatime && e.kind() == io::ErrorKind::PermissionDenied => open(0),
        r => r,
    };
    let r = r.map_err(|e| format!("cannot be opened: {e}"))?;
    let (a, b) = match (f.metadata(), r.metadata()) {
        (Ok(a), Ok(b)) => (a, b),
        _ => return Err("cannot be examined".to_string()),
    };
    if !b.is_file() {
        return Err("changed while it was examined".to_string());
    }
    if (a.dev(), a.ino()) != (b.dev(), b.ino()) {
        return Err("changed while it was examined (different inode)".to_string());
    }
    Ok(r)
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Input {
    Regular,
    ExcludeCram,
    Header,
    Fasta,
    Fai,
}

/// Why an input of this path goes to stock, if it does.
pub fn check_input(p: &Path, cwd: Option<&Path>, cram: bool) -> Result<(), String> {
    inspect_input(
        p,
        cwd,
        if cram {
            Input::ExcludeCram
        } else {
            Input::Regular
        },
    )
    .map(drop)
}

fn inspect_input(p: &Path, cwd: Option<&Path>, kind: Input) -> Result<File, String> {
    let Some(resolved) = resolve(p, cwd)? else {
        return Err("does not exist".to_string());
    };
    let located = locate(p).map_err(unknown)?;
    regular(&located, &resolved)?;
    let f = open_located(&located, kind == Input::Header)?;
    if kind == Input::Fai && f.metadata().map_err(unknown)?.len() == 0 {
        return Err("is an empty FASTA index".into());
    }
    if matches!(kind, Input::ExcludeCram | Input::Fasta | Input::Header) {
        let mut head = Vec::with_capacity(CRAM_MAGIC.len());
        (&f).take(CRAM_MAGIC.len() as u64)
            .read_to_end(&mut head)
            .map_err(|e| format!("cannot be read: {e}"))?;
        if head == CRAM_MAGIC {
            return Err("is CRAM".to_string());
        }
        // A header must start with '>' and a printable name byte.
        // This also excludes gzip and BGZF (1f 8b), even under a plain name.
        if kind == Input::Fasta && !matches!(head.as_slice(), [b'>', b'!'..=b'~', ..]) {
            return Err("does not start with a plain FASTA header".into());
        }
    }
    Ok(f)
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

/// The same for a file that stock may write beside an output: no link either.
fn check_written(p: &Path, cwd: Option<&Path>) -> Result<(), String> {
    check_output(p, cwd)?;
    match std::fs::symlink_metadata(p) {
        Ok(m) if m.is_symlink() => Err("is a link".to_string()),
        _ => Ok(()),
    }
}

/// Splits a path into its directory and its last component, as `java.io.File`
/// does for a value that ends in a plain name; None for one that does not.
fn split_name(v: &str) -> Option<(&Path, &str)> {
    let (dir, name) = match v.rsplit_once('/') {
        None => (".", v),
        Some(("", name)) => ("/", name),
        Some(x) => x,
    };
    is_name(name).then_some((Path::new(dir), name))
}

/// True if the value is one component of a path that stays in its directory.
fn is_name(v: &str) -> bool {
    !v.is_empty() && !v.contains('/') && v != "." && v != ".."
}

/// The endings of `FileExtensions.FASTA`, in place of which
/// `ReferenceSequenceFileFactory.getDefaultDictionaryForReferenceSequence` puts
/// `.dict`.
const FASTA: [&str; 10] = [
    ".fasta",
    ".fasta.gz",
    ".fas",
    ".fas.gz",
    ".fa",
    ".fa.gz",
    ".fna",
    ".fna.gz",
    ".txt",
    ".txt.gz",
];

/// The names under which HTSJDK 5.0.0 looks for a file beside an input of this
/// name, whatever the input holds:
///
/// - `SamFiles.lookForIndex`: `x.bai`, `x.csi` for `x.bam`; `x.crai` and
///   `x.cram.crai` for `x.cram`; for any name `<name>.bai`, `<name>.csi`;
/// - `ReferenceSequenceFileFactory`, `GZIIndex`, `AbstractFastaSequenceFile`:
///   `<name>.fai`, `<name>.gzi`, `<name>.dict`, and `x.dict` for `x.fasta` and
///   the like;
/// - `Tribble.indexFile`, `tabixIndexFile`: `<name>.idx`, `<name>.tbi`.
pub fn companions(name: &str) -> Vec<String> {
    let mut out: Vec<String> = [
        ".bai", ".csi", ".crai", ".fai", ".gzi", ".dict", ".idx", ".tbi",
    ]
    .iter()
    .map(|e| format!("{name}{e}"))
    .collect();
    if let Some(stem) = name.strip_suffix(".bam") {
        out.extend([format!("{stem}.bai"), format!("{stem}.csi")]);
    }
    if let Some(stem) = name.strip_suffix(".cram") {
        out.push(format!("{stem}.crai"));
    }
    let stems = FASTA.iter().filter_map(|e| name.strip_suffix(e));
    out.extend(stems.map(|stem| format!("{stem}.dict")));
    out
}

/// The files beside an input that exist under one of the names of
/// [`companions`], beside the value as it is spelled and beside the file that
/// its links lead to.
fn found_beside(v: &str, cwd: Option<&Path>, targets: &mut Targets) -> Result<Vec<String>, String> {
    let mut places = vec![v.to_string()];
    if let Some(real) = resolve(Path::new(v), cwd)? {
        let real = real.to_str().ok_or("leads to a name that is not UTF-8")?;
        places.push(real.to_string());
    }
    let mut out = Vec::new();
    for place in places {
        let Some((parent, name)) = split_name(&place) else {
            return Err("does not end in a file name".to_string());
        };
        let (dev, ino) = directory_id(parent)?;
        let dir = &place[..place.len() - name.len()];
        for c in companions(name) {
            let path = format!("{dir}{c}");
            match std::fs::symlink_metadata(&path) {
                Ok(_) => out.push(path),
                Err(e) if e.kind() == io::ErrorKind::NotFound => {
                    // This is a possible lookup, not an existing input for
                    // check_distinct. Temp setup must leave it absent.
                    targets.absent.insert(Ident::New(dev, ino, c));
                }
                Err(e) => return Err(format!("has {c} beside it, which {}", unknown(e))),
            }
        }
    }
    Ok(out)
}

/// The names under which stock may write a file beside an output of this name,
/// as stock runs show (`MadeBeside` in `test_preflight.py`):
///
/// - `<name>.md5`: `SAMFileWriterFactory`, `BamFileIoUtils`, `IOUtil`;
/// - `x.bai` for `x.bam` and `<name>.bai` for any other name
///   (`BAMFileWriter.createBamIndex`), CRAM included (`SAMFileWriterFactory`);
/// - `x.bam.bai` for `x.bam` too, when blocks are copied to a file with another
///   header (`BamFileIoUtils.buildOutputStream`: AddCommentsToBam,
///   ReplaceSamHeader);
/// - `<name>.idx` and `<name>.tbi`: the VCF writers; which of the two can depend
///   on where a link leads, so both count;
/// - `<name>.incomplete`: VcfToIntervalList, after a write error;
/// - GatherBamFiles cuts any ending off (`IOUtil.basename`): `x.bai` for `x.txt`.
///
/// They are beside the value as it is spelled, not where its links end.
fn written_beside(tool: &str, name: &str) -> Vec<String> {
    let mut out: Vec<String> = [".md5", ".bai", ".idx", ".tbi", ".incomplete"]
        .iter()
        .map(|e| format!("{name}{e}"))
        .collect();
    let stem = match name.rfind('.') {
        Some(0) if tool == "GatherBamFiles" => None,
        Some(i) if tool == "GatherBamFiles" => Some(&name[..i]),
        _ => name.strip_suffix(".bam"),
    };
    out.extend(stem.map(|stem| format!("{stem}.bai")));
    out
}

/// Which file a path leads to, whatever its spelling.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
enum Ident {
    /// Device and inode, after links.
    File(u64, u64),
    /// Not there yet: device and inode of the directory, and the name.
    New(u64, u64, String),
}

/// An input or output that the value names itself.
struct Named<'a> {
    arg: &'a Arg,
    io: &'a IoUse,
    ident: Ident,
}

type DirId = (u64, u64);

fn directory_id(p: &Path) -> Result<DirId, String> {
    let dir = match locate(p) {
        Ok(dir) => dir,
        Err(e) if e.kind() == io::ErrorKind::NotFound => {
            return Err("has no existing parent directory".to_string());
        }
        Err(e) => return Err(unknown(e)),
    };
    let m = dir.metadata().map_err(unknown)?;
    if !m.is_dir() {
        return Err("has a parent that is not a directory".to_string());
    }
    Ok((m.dev(), m.ino()))
}

/// A successful lookup also traversed the parent. Only a *leaf* may be
/// absent, and only if there isn't even a dangling link in its place.
fn identify(v: &str) -> Result<Ident, String> {
    match locate(Path::new(v)) {
        Ok(f) => {
            let m = f.metadata().map_err(unknown)?;
            return Ok(Ident::File(m.dev(), m.ino()));
        }
        Err(e) if e.kind() == io::ErrorKind::NotFound => {}
        Err(e) => return Err(unknown(e)),
    }
    match std::fs::symlink_metadata(v) {
        Err(e) if e.kind() == io::ErrorKind::NotFound => {}
        Err(e) => return Err(unknown(e)),
        Ok(_) => return Err("is a link to nothing".to_string()),
    }
    let (dir, name) = split_name(v).ok_or("does not end in a file name")?;
    let (dev, ino) = directory_id(dir)?;
    Ok(Ident::New(dev, ino, name.to_string()))
}

/// Why an output goes to stock because it is the file of another argument, if
/// it is.
fn check_distinct(files: &[Named<'_>]) -> Result<(), String> {
    for (i, a) in files.iter().enumerate().filter(|(_, a)| a.io.output) {
        let why = |e: String| format!("{}={} {e}", a.arg.name, a.arg.value);
        if a.io.input {
            return Err(why("is both read and written".to_string()));
        }
        let same = |(j, b): &(usize, &Named<'_>)| *j != i && a.ident == b.ident;
        if let Some((_, b)) = files.iter().enumerate().find(same) {
            return Err(why(format!(
                "is the same file as {}={}",
                b.arg.name, b.arg.value
            )));
        }
    }
    Ok(())
}

/// The names of the files that a tool makes in a directory, as far as they are
/// known.
enum Made {
    /// Nothing but files that were checked by name.
    Known,
    /// Any name.
    Any,
    /// Names that start like this.
    Starts(String),
    /// Names that contain one of these, after [`folded`].
    Contains(Vec<String>),
}

/// A name as it can end up in a file name: a tool keeps letters and digits and
/// may replace anything else by `_` (`IOUtil.makeFileNameSafe`).
fn folded(v: &str) -> String {
    let keep = |c: char| c.is_ascii_alphanumeric() || !c.is_ascii();
    v.trim_matches(|c: char| c <= ' ')
        .chars()
        .map(|c| if keep(c) { c } else { '_' })
        .collect()
}

impl Made {
    /// True if a made file could have this name.
    fn could_be(&self, name: &OsStr) -> bool {
        match self {
            Made::Known => false,
            Made::Any => true,
            Made::Starts(p) => begins(name, p),
            Made::Contains(parts) => match name.to_str() {
                Some(n) => parts.iter().any(|p| folded(n).contains(p.as_str())),
                None => true,
            },
        }
    }
}

fn begins(name: &OsStr, prefix: &str) -> bool {
    name.as_encoded_bytes().starts_with(prefix.as_bytes())
}

/// Why a tool that makes files in this directory goes to stock, if it does.
fn check_dir(
    p: &Path,
    cwd: Option<&Path>,
    made: Made,
    files: &[Named<'_>],
    targets: &mut Targets,
) -> Result<(), String> {
    let at = |e: String| format!("{:?} {e}", p.as_os_str());
    let Some(resolved) = resolve(p, cwd).map_err(at)? else {
        return Err(at("does not exist".to_string()));
    };
    let dir = locate(p).map_err(|e| at(unknown(e)))?;
    let meta = dir.metadata().map_err(|e| at(unknown(e)))?;
    if !meta.is_dir() {
        return Err(at("is not a directory".to_string()));
    }
    let here = fd_path(&dir);
    if std::fs::read_link(&here).map_err(|e| at(unknown(e)))? != resolved {
        return Err(at("changed while it was examined".to_string()));
    }
    let clash = |f: &Named<'_>| {
        at(format!(
            "can get a file that is also {}={}",
            f.arg.name, f.arg.value
        ))
    };
    let mut known: HashMap<(u64, u64), &Named<'_>> = HashMap::new();
    for f in files {
        match &f.ident {
            Ident::File(dev, ino) => {
                known.insert((*dev, *ino), f);
            }
            Ident::New(dev, ino, name)
                if (*dev, *ino) == (meta.dev(), meta.ino()) && made.could_be(OsStr::new(name)) =>
            {
                return Err(clash(f));
            }
            _ => {}
        }
    }
    let cannot_list = |e: io::Error| at(format!("cannot be listed: {e}"));
    for (n, entry) in std::fs::read_dir(&here).map_err(cannot_list)?.enumerate() {
        if n == MAX_ENTRIES {
            return Err(at(format!("holds more than {MAX_ENTRIES} entries")));
        }
        let name = entry.map_err(cannot_list)?.file_name();
        let holds = |e: &str| at(format!("holds {name:?}, {e}"));
        // not the listing's own type: that one misses a device mounted on a file
        let m = match std::fs::symlink_metadata(here.join(&name)) {
            Ok(m) => m,
            Err(e) => return Err(holds(&format!("which {}", unknown(e)))),
        };
        if let Some(f) = known.get(&(m.dev(), m.ino()))
            && made.could_be(&name)
        {
            return Err(clash(f));
        }
        if m.is_file() {
            continue;
        }
        if !m.is_dir() {
            return Err(holds("which is not a regular file or a directory"));
        }
        if matches!(made, Made::Starts(_)) && made.could_be(&name) {
            return Err(holds("which is a directory named like an output"));
        }
    }
    if !matches!(made, Made::Known) {
        let id = (meta.dev(), meta.ino());
        targets.writers.insert(id);
        targets.made.push((id, made));
    }
    Ok(())
}

/// Why two arguments that say where the tool makes files go to stock, if they
/// do: such files are not compared with each other, as their names are not
/// known. One `dir` and one `beside` are fine: the output beside which files
/// are made is compared with what the directory can get.
fn check_places(given: &[(&Arg, &IoUse)]) -> Result<(), String> {
    let of = |beside: bool| {
        given.iter().filter(move |(_, io)| match io.form {
            Form::Beside => beside,
            Form::Dir | Form::Prefix => !beside,
            _ => false,
        })
    };
    let prefix = given.iter().any(|(_, io)| io.form == Form::Prefix);
    let clash = of(false).nth(1).is_some()
        || of(true).nth(1).is_some()
        || (prefix && of(true).next().is_some());
    if clash {
        let names: Vec<&str> = of(false)
            .chain(of(true))
            .map(|(a, _)| a.name.as_str())
            .collect();
        return Err(format!(
            "more than one argument says where files are made ({})",
            names.join(", ")
        ));
    }
    Ok(())
}

/// The path of an output that is not given, and its directory; None if the
/// launcher cannot work it out.
fn made_path(m: &MadeOutput, input: &str) -> Option<(String, String)> {
    let (_, name) = split_name(input)?;
    let cut = m.cuts.iter().find_map(|c| name.strip_suffix(c));
    if m.cuts.len() > 1 && cut.is_none() {
        return None;
    }
    let made = format!("{}{}", cut.unwrap_or(name), m.add);
    let dir = match m.directory {
        MadeIn::Work => "",
        MadeIn::Input => &input[..input.len() - name.len()],
    };
    let shown = if dir.is_empty() { "." } else { dir };
    Some((format!("{dir}{made}"), shown.to_string()))
}

/// Why an output goes to stock because of the files that the tool makes beside
/// it or from it, if it does. `parts` are the values that become part of a file
/// name; `has_dir`: an argument gives the directory for them.
fn check_made(
    io: &IoUse,
    v: &str,
    cwd: Option<&Path>,
    files: &[Named<'_>],
    parts: &[String],
    has_dir: bool,
    targets: &mut Targets,
) -> Result<(), String> {
    let split = || split_name(v).ok_or("does not end in a file name".to_string());
    match io.form {
        Form::Path | Form::Tmp | Form::Tree => Ok(()),
        Form::Beside => {
            let made = match parts {
                [] => Made::Any,
                p => Made::Contains(p.to_vec()),
            };
            check_dir(split()?.0, cwd, made, files, targets)
                .map_err(|e| format!("makes files in a directory: {e}"))
        }
        Form::Dir => check_dir(Path::new(v), cwd, Made::Any, files, targets)
            .map_err(|e| format!("is a directory to make files in: {e}")),
        Form::Prefix => {
            let (dir, name) = split()?;
            check_dir(dir, cwd, Made::Starts(name.to_string()), files, targets)
                .map_err(|e| format!("is a prefix in a directory: {e}"))
        }
        Form::Name if !is_name(v) => Err("is not a plain part of a file name".to_string()),
        Form::Name if !has_dir => Err("is given without the directory".to_string()),
        Form::Name => Ok(()),
        Form::Derived => Err("stands for files the launcher cannot name".to_string()),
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

/// What temporary-directory setup must leave alone. Keep the directory
/// identities even for names derived by the tool and names reached by links.
#[derive(Default)]
pub struct Targets {
    tree: Tree,
    header_check: Option<Check>,
    headers: Vec<precheck::Header>,
    lookups: Vec<PathBuf>,
    temporary: Vec<PathBuf>,
    absent: HashSet<Ident>,
    writers: HashSet<DirId>,
    made: Vec<(DirId, Made)>,
}

/// Canonical arguments only. Explicit tokens win over reviewed defaults.
/// Return the output roots that must be absent for the selected modes.
pub(crate) fn modes<'a>(table: &'a Table, args: &[Arg]) -> Result<Vec<&'a str>, String> {
    let mut roots = Vec::new();
    for (name, condition, default) in &table.conditions {
        let arg = args.iter().find(|a| &a.name == name);
        let allowed = match condition {
            Condition::Absent => arg.is_none(),
            Condition::Present => arg.is_some(),
            Condition::Values { allowed, fresh } => {
                let value = arg.map(|a| &a.value).or(default.as_ref());
                if let (Some(v), Some((other, root))) = (value, fresh)
                    && other.contains(v)
                {
                    if !args.iter().any(|a| &a.name == root) {
                        return Err(format!("{name}={v} needs a fresh {root}"));
                    }
                    roots.push(root.as_str());
                    continue;
                }
                value.is_some_and(|v| allowed.contains(v))
            }
        };
        if !allowed {
            return Err(format!("{name} is outside the reviewed file modes"));
        }
    }
    Ok(roots)
}

/// Expand before inspecting any file. A base is a spelling, not a file.
/// Every resulting path joins the same alias, sidecar, TMP and record checks
/// as an explicit argument. Leave unknown derived arguments to check_made.
fn expand_files(
    table: &Table,
    args: &[Arg],
    cwd: Option<&Path>,
) -> Result<Vec<(Arg, IoUse)>, String> {
    let mut paths = Vec::new();
    for (group, role) in &table.files {
        let given = |name: &str| args.iter().find(|a| a.name == name);
        let target = &group.target;
        let mut expand = |base: &Arg| -> Result<(), String> {
            if !routing::is_plain_path(&base.value, cwd) {
                return Err(format!("{} is not a plain prefix", base.name));
            }
            let ext = group
                .extension
                .as_deref()
                .and_then(given)
                .map_or("", |a| a.value.as_str());
            if !ext.is_empty() && !is_name(ext) {
                return Err(format!("{target} has a non-component extension"));
            }
            for suffix in &group.suffixes {
                let (ending, tail) = match suffix.strip_suffix('+') {
                    Some(s) => (s, ext),
                    None => (suffix.as_str(), ""),
                };
                let value = format!("{}{ending}{tail}", base.value);
                paths.push((
                    Arg {
                        name: target.clone(),
                        value,
                    },
                    IoUse {
                        form: Form::Path,
                        ..role.clone()
                    },
                ));
            }
            Ok(())
        };
        if group.sources.is_empty() {
            for base in args.iter().filter(|a| &a.name == target) {
                expand(base)?;
            }
        } else if given(target).is_none() {
            let base = group
                .sources
                .iter()
                .find_map(|s| given(s))
                .ok_or_else(|| format!("{target} has no prefix"))?;
            expand(base)?;
        }
    }
    Ok(paths)
}

// A run is a closed set of regular files. In addition to refusing links
// inside it, retain directory identities for aliases through *outside*
// links, including the temporary and provenance paths checked later.
#[derive(Default)]
struct Tree {
    dirs: HashSet<DirId>,
    ancestors: HashSet<DirId>,
    implicit: Vec<Arg>,
}

impl Tree {
    fn outside(&self, p: &Path, directory: bool) -> Result<(), String> {
        if self.dirs.is_empty() {
            return Ok(());
        }
        let mut at = p;
        loop {
            match locate(at) {
                Ok(f) => {
                    let m = f.metadata().map_err(unknown)?;
                    let id = (m.dev(), m.ino());
                    if self.dirs.contains(&id)
                        || directory && at == p && self.ancestors.contains(&id)
                    {
                        return Err("overlaps an input tree".into());
                    }
                    return Ok(());
                }
                Err(e) if e.kind() == io::ErrorKind::NotFound => {
                    at = at.parent().ok_or("unknown output ancestor")?;
                    if at.as_os_str().is_empty() {
                        at = Path::new(".");
                    }
                }
                Err(e) => return Err(unknown(e)),
            }
        }
    }

    fn output(&self, a: &Arg, form: Form) -> Result<(), String> {
        if self.dirs.is_empty() {
            return Ok(());
        }
        let p = Path::new(&a.value);
        match form {
            Form::Dir | Form::Beside | Form::Tmp => self.outside(p, true),
            Form::Path | Form::Prefix => {
                if std::fs::symlink_metadata(p).is_ok_and(|m| m.is_symlink()) {
                    return Err("linked output near run tree".into());
                }
                self.outside(p, true)?;
                self.outside(split_name(&a.value).ok_or("invalid output name")?.0, false)
            }
            _ => Ok(()),
        }
    }
}

const TREE_LIMIT: Duration = Duration::from_secs(3);
const TREE_ENTRIES: usize = 4096;
const TREE_FILE: usize = 1 << 20;

fn read_small(path: &Path, limit: usize, cwd: Option<&Path>) -> Result<Vec<u8>, String> {
    let resolved = resolve(path, cwd)?.ok_or("missing input")?;
    let located = locate(path).map_err(unknown)?;
    regular(&located, &resolved)?;
    let file = open_located(&located, true)?;
    let m = file.metadata().map_err(unknown)?;
    if m.nlink() != 1 || m.len() > limit as u64 {
        return Err("linked or oversized run file".into());
    }
    let mut data = Vec::new();
    file.take(limit as u64 + 1)
        .read_to_end(&mut data)
        .map_err(unknown)?;
    if data.len() != m.len() as usize {
        return Err("run file changed".into());
    }
    Ok(data)
}

fn scan_tree(tool: &str, args: &[Arg], cwd: Option<&Path>) -> Result<Tree, String> {
    use rupicard_core::helpers::hts_runfolder as run;
    let start = Instant::now();
    let get = |name: &str| {
        args.iter()
            .find(|a| a.name == name)
            .map(|a| a.value.as_str())
    };
    let check = tool == "CheckIlluminaDirectory";
    let lane_metrics = tool == "CollectIlluminaLaneMetrics";
    let base = if lane_metrics {
        Path::new(get("RUN_DIRECTORY").ok_or("missing RUN_DIRECTORY")?)
    } else {
        let name = if check { "LANES" } else { "LANE" };
        if !get(name).is_some_and(|s| s.trim_start_matches('0') == "1")
            || args.iter().filter(|a| a.name == name).count() != 1
        {
            return Err("expected lane 1 only".into());
        }
        let base = get("BASECALLS_DIR").ok_or("missing BASECALLS_DIR")?;
        if get("BARCODES_DIR").is_some_and(|v| v != base) {
            return Err("separate barcode tree".into());
        }
        if !Path::new(base).ends_with("Intensities/BaseCalls") {
            return Err("unsupported BaseCalls path".into());
        }
        Path::new(base)
    };
    let absolute = if base.is_absolute() {
        base.to_owned()
    } else {
        cwd.ok_or("unknown run parent")?.join(base)
    };
    if resolve(&absolute, cwd)?.as_ref() != Some(&absolute) {
        return Err("missing or linked run directory".into());
    }
    let root = if lane_metrics {
        absolute.as_path()
    } else if check {
        if !absolute.ends_with("Data/Intensities/BaseCalls") {
            return Err("unknown InterOp root".into());
        }
        absolute.ancestors().nth(3).ok_or("missing run root")?
    } else {
        absolute.parent().ok_or("missing Intensities")?
    };
    let mut tree = Tree::default();
    for p in root.ancestors().skip(1) {
        tree.ancestors.insert(directory_id(p)?);
    }
    let mut todo = vec![root.to_owned()];
    let mut files = run::Files::new();
    let mut count = 0;
    let mut bytes = 0;
    while let Some(dir) = todo.pop() {
        let f = locate(&dir).map_err(unknown)?;
        if std::fs::read_link(fd_path(&f)).map_err(unknown)? != dir
            || !tree.dirs.insert(directory_id(&dir)?)
        {
            return Err("changed or repeated run directory".into());
        }
        let mut empty = true;
        for entry in std::fs::read_dir(fd_path(&f)).map_err(unknown)? {
            empty = false;
            count += 1;
            if count > TREE_ENTRIES || start.elapsed() > TREE_LIMIT {
                return Err("run tree limit exceeded".into());
            }
            let name = entry
                .map_err(unknown)?
                .file_name()
                .into_string()
                .map_err(|_| "non-UTF8 run name")?;
            if name.len() > 96
                || name.starts_with('.')
                || !name
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b"._-".contains(&b))
            {
                return Err("unrecognised run name".into());
            }
            let p = dir.join(name);
            let relative = p.strip_prefix(root).map_err(|_| "outside run")?;
            let m = std::fs::symlink_metadata(&p).map_err(unknown)?;
            if m.is_dir() && relative.components().count() <= 6 {
                todo.push(p);
            } else if m.is_file() {
                let key = relative.to_str().ok_or("invalid run name")?.to_string();
                let raw = read_small(&p, TREE_FILE, cwd)?;
                let data = if key.ends_with(".gz") {
                    run::gunzip(&raw, TREE_FILE)?
                } else {
                    raw
                };
                bytes += data.len() + m.len() as usize;
                if bytes > 32 << 20 {
                    return Err("run byte limit exceeded".into());
                }
                if files.insert(key, data).is_some() {
                    return Err("duplicate run path".into());
                }
            } else {
                return Err("link, special file or deep run directory".into());
            }
        }
        if empty {
            return Err("empty run directory".into());
        }
    }
    if lane_metrics {
        run::lane_files(files)?;
        return Ok(tree);
    }
    let expected = if check {
        let tiles = run::expected(&files.remove(run::INTEROP).ok_or("missing tile metrics")?)?;
        files = files
            .into_iter()
            .map(|(p, v)| {
                Ok::<_, String>((
                    p.strip_prefix("Data/Intensities/")
                        .ok_or("unexpected run path")?
                        .to_owned(),
                    v,
                ))
            })
            .collect::<Result<_, _>>()?;
        Some(tiles)
    } else {
        None
    };
    if let Some(path) = get("BARCODE_FILE").or_else(|| get("INPUT")) {
        if [".gz", ".gzip", ".bfq"].iter().any(|s| path.ends_with(s)) {
            return Err("compressed barcode sheet".into());
        }
        run::sheet(&read_small(Path::new(path), 16384, cwd)?)?;
    }
    let limit = get("MAX_RECORDS_IN_RAM")
        .unwrap_or("500000")
        .parse()
        .map_err(|_| "unknown RAM limit")?;
    let tiles = run::basecalls(
        files,
        tool,
        get("READ_STRUCTURE"),
        get("INPUT").is_some(),
        get("FIRST_TILE"),
        limit,
    )?;
    if expected.is_some_and(|numbers| numbers != tiles) {
        return Err("InterOp tile set differs from run".into());
    }
    if tool == "ExtractIlluminaBarcodes" && get("OUTPUT_DIR").is_none() {
        for tile in tiles {
            tree.implicit.push(Arg {
                name: "OUTPUT_DIR".into(),
                value: format!("{}/s_1_{tile}_barcode.txt", base.display()),
            });
        }
    }
    Ok(tree)
}

fn run_tree(table: &Table, args: &[Arg], cwd: Option<&Path>) -> Result<Tree, String> {
    if !table
        .names
        .iter()
        .any(|n| n.io.as_ref().is_some_and(|i| i.form == Form::Tree))
    {
        return Ok(Tree::default());
    }
    let (tx, rx) = mpsc::channel();
    let (tool, args, cwd) = (
        table.tool.clone(),
        args.to_vec(),
        cwd.map(Path::to_path_buf),
    );
    // Never wait indefinitely for a directory listing, open or read.
    let worker = std::thread::Builder::new()
        .spawn(move || {
            let _ = tx.send(scan_tree(&tool, &args, cwd.as_deref()));
        })
        .map_err(unknown)?;
    let result = rx
        .recv_timeout(TREE_LIMIT)
        .map_err(|_| "run tree inspection timed out")?;
    worker.join().map_err(|_| "run tree inspection failed")?;
    result
}

/// A rule with no file checks still has to pass temporary-directory setup.
fn check_files(
    table: &Table,
    rule: &Rule,
    args: &[Arg],
    cwd: Option<&Path>,
    protect_record: bool,
) -> Result<Targets, String> {
    let roots = modes(table, args)?;
    let mut targets = Targets::default();
    if rule.preflight.is_empty() && !protect_record {
        return Ok(targets);
    }
    // Every look at a file is confirmed through /proc/self/fd.
    if !Path::new("/proc/self/fd").is_dir() {
        return Err("/proc is not available".to_string());
    }
    let asked = |c: Check| rule.preflight.contains(&c);
    let cram = asked(Check::InputCram);
    let count = args.iter().filter(|a| a.name == "INPUT").count();
    if asked(Check::MergeOrderSorted)
        && args.iter().any(|a| a.name == "ASSUME_SORTED")
        && args.iter().any(|a| a.name == "ASSUME_SORT_ORDER")
    {
        return Err("conflicting sort assumptions".into());
    }
    let flag = |name: &str| args.iter().any(|a| a.name == name && a.value == "true");
    let bam_index = asked(Check::IndexedBamOutput) && flag("CREATE_INDEX");
    let block_copy = bam_index
        && matches!(table.tool.as_str(), "GatherBamFiles" | "ReplaceSamHeader")
        && args
            .iter()
            .filter(|a| a.name == "INPUT")
            .all(|a| a.value.ends_with(".bam"));
    if block_copy {
        // Coordinate headers alone do not establish order between BAMs.
        // A failed Java worker can still leave a successful main thread.
        if count != 1 {
            return Err("indexed block copy requires a single BAM".into());
        }
        targets.header_check = Some(Check::IndexedBamOutput);
    } else if asked(Check::Vcf) {
        targets.header_check = Some(Check::Vcf);
    } else if asked(Check::OneLibrary) {
        targets.header_check = Some(Check::OneLibrary);
    } else if asked(Check::MergeOrderSorted) && count != 1 {
        // A single reader is never compared, even when re-sorting.
        targets.header_check = Some(Check::MergeOrderSorted);
    }
    let used = |io: &IoUse| (io.input || io.output) && io.form != Form::Tmp;
    // SplitSamByLibrary initializes OUTPUT to new File(".").getAbsoluteFile().
    // Supply that directory only to the file checks. Keep argv and Barclay intact.
    let implicit = Arg {
        name: "OUTPUT".into(),
        value: ".".into(),
    };
    let default_dir = table.tool == "SplitSamByLibrary"
        && asked(Check::OneLibrary)
        && !args.iter().any(|a| a.name == "OUTPUT");
    let mut with_dir;
    let args = if default_dir {
        if !table
            .defaults
            .iter()
            .any(|(n, io)| n == "OUTPUT" && io.output && io.form == Form::Dir)
        {
            return Err("cannot check default OUTPUT directory".into());
        }
        with_dir = args.to_vec();
        with_dir.push(implicit);
        &with_dir[..]
    } else {
        args
    };
    for (n, io) in &table.defaults {
        if used(io) && !args.iter().any(|a| &a.name == n) {
            // SplitSamByNumberOfReads.java initializes OUT_PREFIX to
            // "shard", a single safe component. Form::Dir below checks
            // *every* entry against inputs, independent of the prefix.
            if table.tool == "SplitSamByNumberOfReads"
                && n == "OUT_PREFIX"
                && io.output
                && io.form == Form::Name
                && args.iter().any(|a| a.name == "OUTPUT")
                && table.names.iter().any(|d| {
                    d.canonical == "OUTPUT"
                        && d.io
                            .as_ref()
                            .is_some_and(|o| o.output && o.form == Form::Dir)
                })
            {
                continue;
            }
            return Err(format!("{n} is not given and has a default"));
        }
    }
    let why = |a: &Arg, e: String| format!("{}={} {e}", a.name, a.value);
    // outputs that are not given and made all the same
    let path_out = IoUse {
        input: false,
        output: true,
        form: Form::Path,
        endings: Vec::new(),
    };
    let mut made: Vec<(Arg, String)> = Vec::new();
    for m in &table.made {
        if args.iter().any(|a| a.name == m.output) {
            continue;
        }
        let from = args.iter().find(|a| a.name == m.input);
        let Some((path, dir)) = from.and_then(|a| made_path(m, &a.value)) else {
            return Err(format!(
                "{} is not given, and its name cannot be told from {}",
                m.output, m.input
            ));
        };
        made.push((
            Arg {
                name: m.output.clone(),
                value: path,
            },
            dir,
        ));
    }
    targets.tree = run_tree(table, args, cwd)?;
    let implicit_tiles = std::mem::take(&mut targets.tree.implicit);
    let expanded = expand_files(table, args, cwd)?;
    if asked(Check::VariantMetrics) {
        use rupicard_core::picard::vcf::accumulate_variant_calling_metrics as variant;
        if table.tool != "AccumulateVariantCallingMetrics" || count == 0 {
            return Err("variant-metrics requires at least one variant prefix".into());
        }
        let inputs: Vec<_> = expanded.iter().filter(|(_, io)| io.input).collect();
        if inputs.len() != count * 2 {
            return Err("missing variant metrics pair".into());
        }
        // Keep the former total budget (eight pairs of 1 MiB files)
        // while allowing more shards of smaller reports.
        let mut remaining = 16 << 20;
        for (i, (a, _)) in inputs.into_iter().enumerate() {
            let detail = i % 2 == 0;
            let data = read_small(Path::new(&a.value), remaining.min(1 << 20), cwd)
                .map_err(|e| why(a, e))?;
            remaining -= data.len();
            if !a.value.ends_with(variant::suffix(detail)) || !variant::supports(&data, detail) {
                return Err(why(a, "unsupported variant metrics".into()));
            }
        }
    }
    let mut given: Vec<(&Arg, &IoUse)> = args
        .iter()
        .filter_map(|a| {
            let def = table.names.iter().find(|d| d.canonical == a.name)?;
            let io = def.io.as_ref().filter(|io| used(io))?;
            if io.form == Form::Derived
                && table
                    .files
                    .iter()
                    .any(|(g, _)| g.target == a.name || g.sources.contains(&a.name))
            {
                return None;
            }
            Some((a, io))
        })
        .chain(made.iter().map(|(a, _)| (a, &path_out)))
        .chain(expanded.iter().map(|(a, io)| (a, io)))
        .collect();
    for &(a, io) in &given {
        if io.output {
            targets.tree.output(a, io.form).map_err(|e| why(a, e))?;
        }
    }
    given.extend(implicit_tiles.iter().map(|a| (a, &path_out)));
    let indexed = asked(Check::ReferenceFastaIndexed);
    if indexed
        && !given
            .iter()
            .any(|(a, io)| a.name == "REFERENCE_SEQUENCE" && io.input && io.form == Form::Path)
    {
        return Err("reference-fasta-indexed needs REFERENCE_SEQUENCE".into());
    }
    let path_in = IoUse {
        input: true,
        output: false,
        ..path_out.clone()
    };
    let mut beside: Vec<Arg> = Vec::new();
    let mut files: Vec<Named<'_>> = Vec::new();
    for &(a, io) in &given {
        if !matches!(io.form, Form::Path | Form::Beside) {
            continue;
        }
        let p = Path::new(&a.value);
        // whatever was asked: the files it lists cannot be compared
        if io.input && is_list(&a.value, &io.endings) {
            return Err(why(a, "is read as a list of files".to_string()));
        }
        if indexed && a.name == "REFERENCE_SEQUENCE" {
            if !a.value.ends_with(".fa") && !a.value.ends_with(".fasta") {
                return Err(why(a, "does not end in .fa or .fasta".into()));
            }
            inspect_input(p, cwd, Input::Fasta).map_err(|e| why(a, e))?;
        } else if io.input
            && targets.header_check.is_some()
            && (a.name == "INPUT" || (block_copy && a.name == "HEADER"))
        {
            let file = inspect_input(p, cwd, Input::Header).map_err(|e| why(a, e))?;
            targets.headers.push(precheck::Header::new(&a.value, file)?);
        } else if io.input && (cram || asked(Check::InputRegular)) {
            check_input(p, cwd, cram).map_err(|e| why(a, e))?;
        }
        if io.output && asked(Check::OutputRegular) {
            check_output(p, cwd).map_err(|e| why(a, e))?;
        }
        let ident = identify(&a.value).map_err(|e| why(a, e))?;
        // A fresh tree can contain no existing link or file. identify
        // requires its parent to exist, as it does for every other output.
        // The root participates in check_distinct and targets.absent below.
        if roots.contains(&a.name.as_str()) && !matches!(ident, Ident::New(..)) {
            return Err(why(a, "must be a new output directory".into()));
        }
        files.push(Named { arg: a, io, ident });
    }
    // files that HTSJDK finds beside the inputs are inputs
    for &(a, _) in given
        .iter()
        .filter(|(_, io)| io.input && io.form != Form::Tree)
    {
        let companions = found_beside(&a.value, cwd, &mut targets).map_err(|e| why(a, e))?;
        // An index beside a symlink target alone does not satisfy the
        // lookup beside the spelling that the reference reader receives.
        let index = (indexed && a.name == "REFERENCE_SEQUENCE").then(|| format!("{}.fai", a.value));
        if let Some(path) = &index
            && !companions.contains(path)
        {
            return Err(why(a, format!("has no FASTA index {path}")));
        }
        for path in companions {
            let kind = if index.as_ref() == Some(&path) {
                Input::Fai
            } else {
                Input::Regular
            };
            inspect_input(Path::new(&path), cwd, kind)
                .map_err(|e| why(a, format!("has {path} beside it, which {e}")))?;
            beside.push(Arg {
                name: format!("a file beside {}", a.name),
                value: path,
            });
        }
    }
    let inputs_beside = beside.len();
    // files that stock may write beside the outputs are outputs
    let outputs = given
        .iter()
        .filter(|(_, io)| io.output && matches!(io.form, Form::Path | Form::Beside));
    for &(a, _) in outputs {
        let (parent, name) = split_name(&a.value)
            .ok_or_else(|| why(a, "does not end in a file name".to_string()))?;
        // Include the parent even if every output already exists. The tool
        // may remove and recreate a file. Side outputs share this parent.
        targets
            .writers
            .insert(directory_id(parent).map_err(|e| why(a, e))?);
        let dir = &a.value[..a.value.len() - name.len()];
        // The JVM can report a failed index open on a separate thread,
        // sometimes racing the copy and the digest close. Only admit fresh
        // sidecars in a directory the caller owns and can write.
        if bam_index && a.name == "OUTPUT" {
            let status = std::fs::read_to_string("/proc/self/status").map_err(unknown)?;
            let meta = std::fs::metadata(parent).map_err(unknown)?;
            if meta.mode() & 0o300 != 0o300
                || user_id(&status).and_then(|s| s.parse::<u32>().ok()) != Some(meta.uid())
            {
                return Err(why(a, "requires an owned, writable index directory".into()));
            }
            if name == ".bam" {
                return Err(why(a, "missing BAM basename".into()));
            }
            let index = if block_copy && table.tool == "ReplaceSamHeader" {
                PathBuf::from(format!("{}.bai", a.value))
            } else {
                Path::new(&a.value).with_extension("bai")
            };
            absent(&index, "existing BAM index").map_err(|e| why(a, e))?;
            if flag("CREATE_MD5_FILE") {
                absent(
                    Path::new(&format!("{}.md5", a.value)),
                    "existing BAM digest",
                )
                .map_err(|e| why(a, e))?;
            }
        }
        for n in written_beside(&table.tool, name) {
            let path = format!("{dir}{n}");
            if asked(Check::OutputRegular) {
                check_written(Path::new(&path), cwd)
                    .map_err(|e| why(a, format!("has {path} beside it, which {e}")))?;
            }
            beside.push(Arg {
                name: format!("a file beside {}", a.name),
                value: path,
            });
        }
    }
    for (i, a) in beside.iter().enumerate() {
        files.push(Named {
            arg: a,
            io: if i < inputs_beside {
                &path_in
            } else {
                &path_out
            },
            ident: identify(&a.value).map_err(|e| why(a, e))?,
        });
    }
    check_distinct(&files)?;
    for (a, dir) in &made {
        check_dir(Path::new(dir), cwd, Made::Known, &files, &mut targets)
            .map_err(|e| why(a, format!("is made in a directory: {e}")))?;
    }
    check_places(&given)?;
    let parts: Vec<String> = given
        .iter()
        .filter(|(_, io)| io.form == Form::Name)
        .map(|(a, _)| folded(&a.value))
        .collect();
    for (i, p) in parts.iter().enumerate() {
        if parts[..i].contains(p) {
            return Err(format!("two arguments can give one file name ({p:?})"));
        }
    }
    let has_dir = given
        .iter()
        .any(|(_, io)| matches!(io.form, Form::Dir | Form::Beside));
    for &(a, io) in &given {
        check_made(io, &a.value, cwd, &files, &parts, has_dir, &mut targets)
            .map_err(|e| why(a, e))?;
    }
    for f in files {
        if matches!(f.ident, Ident::New(..)) {
            targets.absent.insert(f.ident);
        }
    }
    Ok(targets)
}

/// Files in the working directory that make the JVM print a warning.
pub const HOTSPOT_FILES: [&str; 2] = [".hotspotrc", ".hotspot_compiler"];

/// The files stock's cloud library looks for, below the home directory. With an
/// `active_config` it reads another configuration than `config_default`; that
/// one exists then too, so these four are enough.
pub const CLOUD_FILES: [&str; 4] = [
    ".config/gcloud/active_config",
    ".config/gcloud/application_default_credentials.json",
    ".config/gcloud/configurations/config_default",
    ".config/gcloud/properties",
];

/// Refuses an entry of any kind, a dangling link included, and one of which it
/// cannot be told whether it exists.
fn absent(p: &Path, reader: &str) -> Result<(), String> {
    match std::fs::symlink_metadata(p) {
        Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(()),
        Err(e) => Err(format!("{p:?} {}", unknown(e))),
        Ok(_) => Err(format!("{p:?} exists: {reader}")),
    }
}

/// The real user id, from `/proc/self/status`: std has no getuid.
fn user_id(status: &str) -> Option<&str> {
    let line = status.lines().find_map(|l| l.strip_prefix("Uid:"))?;
    line.split_ascii_whitespace().next()
}

/// Whether SIGCHLD is neither blocked nor ignored (L315). Blocked, the end of a
/// child would leave a pending signal that java inherits; ignored, nobody can
/// tell how the child ended. Without both masks the answer is no.
fn children_can_be_awaited(status: &str) -> bool {
    const SIGCHLD: u64 = 1 << 16; // signal 17 on x86_64 and aarch64
    ["SigBlk:", "SigIgn:"].iter().all(|name| {
        let mask = status.lines().find_map(|l| l.strip_prefix(name));
        mask.and_then(|m| u64::from_str_radix(m.trim(), 16).ok())
            .is_some_and(|m| m & SIGCHLD == 0)
    })
}

/// Whether the C library takes a user from `/etc/passwd` before it asks anyone
/// else.
fn passwd_decides(nsswitch: &str) -> bool {
    let mut rows = nsswitch.lines().filter_map(|l| {
        let (name, sources) = l.split('#').next()?.split_once(':')?;
        (name.trim() == "passwd").then_some(sources)
    });
    let (Some(sources), None) = (rows.next(), rows.next()) else {
        return false;
    };
    let mut sources = sources.split_ascii_whitespace();
    // an action in brackets after it can change what its answer means
    sources.next() == Some("files") && !sources.next().is_some_and(|s| s.starts_with('['))
}

/// Keep user.name and user.home from the same lookup, including for getent.
struct Account {
    name: Vec<u8>,
    home: PathBuf,
}

struct PasswdRow<'a> {
    id: &'a [u8],
    name: &'a [u8],
    dir: &'a [u8],
}

impl PasswdRow<'_> {
    fn account(&self) -> Result<Account, String> {
        Ok(Account {
            name: self.name.to_vec(),
            home: plain_directory(self.dir)?,
        })
    }
}

/// Only plain rows of `/etc/passwd`. The C library accepts more than this does.
fn passwd_row(row: &[u8]) -> Option<PasswdRow<'_>> {
    let f: Vec<&[u8]> = row.split(|b| *b == b':').collect();
    let name = f[0].first()?;
    // Linux uid_t and gid_t here are unsigned 32-bit. Reject signs,
    // spaces and embedded NULs even where libc might consume a prefix.
    let number = |v: &[u8]| {
        v.iter().all(u8::is_ascii_digit)
            && std::str::from_utf8(v).is_ok_and(|n| n.parse::<u32>().is_ok())
    };
    let plain = f.len() == 7
        && !row.contains(&0)
        && (name.is_ascii_alphanumeric() || *name == b'_')
        && number(f[2])
        && number(f[3])
        && (f[2] == b"0" || f[2][0] != b'0');
    plain.then(|| PasswdRow {
        id: f[2],
        name: f[0],
        dir: f[5],
    })
}

/// A home directory as the JVM takes it without decoding anything.
fn plain_directory(d: &[u8]) -> Result<PathBuf, String> {
    match std::str::from_utf8(d) {
        Ok(d) if d.starts_with('/') && d.bytes().all(|b| (0x20..0x7F).contains(&b)) => {
            Ok(PathBuf::from(d))
        }
        _ => Err("the home directory is not an absolute path in printable ASCII".to_string()),
    }
}

/// The home directory in the first row of `/etc/passwd` with the user's id, if
/// there is one. A row before it that is not understood refuses.
fn home_of(uid: &str, passwd: &[u8]) -> Result<Option<Account>, String> {
    for row in passwd.split(|b| *b == b'\n') {
        if row.is_empty() || row[0] == b'#' {
            continue;
        }
        let entry = passwd_row(row).ok_or("/etc/passwd has a row that is not understood")?;
        if entry.id == uid.as_bytes() {
            return entry.account().map(Some);
        }
    }
    Ok(None)
}

/// Asks the C library for a user who is not in `/etc/passwd` (LDAP, SSSD).
const GETENT: &str = "/usr/bin/getent";
/// How long it may take. A directory service that is slower costs stock the
/// same again, so nothing is lost by leaving it the run.
const GETENT_LIMIT: Duration = Duration::from_secs(2);
/// More than any row: the rest is not read, and the answer is refused.
const GETENT_MOST: u64 = 65_536;

/// The home directory of a user from `getent passwd <uid>`, which asks the
/// sources of `/etc/nsswitch.conf` as the JVM will. It gets no environment, no
/// input, and nobody sees its messages.
fn home_from_getent(uid: &str) -> Result<Account, String> {
    let asked = |e: io::Error| format!("{GETENT} cannot be asked: {e}");
    let end = Instant::now() + GETENT_LIMIT;
    let mut child = Command::new(GETENT)
        .args(["passwd", uid])
        .env_clear()
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::null())
        .spawn()
        .map_err(asked)?;
    let out = child.stdout.take();
    let (tx, rx) = mpsc::channel();
    // std cannot wait for a pipe with a time limit, a channel can
    std::thread::spawn(move || {
        let mut text = Vec::new();
        let read = out.map(|o| o.take(GETENT_MOST + 1).read_to_end(&mut text));
        let _ = tx.send(read.transpose().map(|_| text));
    });
    let text = rx.recv_timeout(GETENT_LIMIT);
    let status = loop {
        match child.try_wait() {
            Ok(Some(status)) => break Ok(status),
            Ok(None) if text.is_ok() && Instant::now() < end => {
                std::thread::sleep(Duration::from_micros(50));
            }
            Ok(None) => {
                let _ = child.kill();
                let _ = child.wait();
                break Err(format!("{GETENT} does not answer in time"));
            }
            Err(e) => break Err(asked(e)),
        }
    }?;
    let text = text
        .map_err(|_| format!("{GETENT} does not answer in time"))?
        .map_err(asked)?;
    if !status.success() {
        return Err(format!("{GETENT} knows no user {uid} ({status})"));
    }
    if text.len() as u64 > GETENT_MOST {
        return Err(format!("{GETENT} gives more than {GETENT_MOST} bytes"));
    }
    let row = text.strip_suffix(b"\n").filter(|t| !t.contains(&b'\n'));
    match row.and_then(passwd_row) {
        Some(entry) if entry.id == uid.as_bytes() => entry.account(),
        _ => Err(format!("{GETENT} does not give one row for user {uid}")),
    }
}

/// The JVM's `user.home`: that of the user's row, wherever the C library finds
/// it. HOME has no part in it.
fn home() -> Result<Account, String> {
    let read = |p: &str| std::fs::read(p).map_err(|e| format!("{p} cannot be read: {e}"));
    let text = |p: &str| read(p).map(|b| String::from_utf8_lossy(&b).into_owned());
    let status = text("/proc/self/status")?;
    let uid = user_id(&status).ok_or("/proc/self/status has no user id")?;
    let nss = text("/etc/nsswitch.conf")?;
    if !nss
        .bytes()
        .all(|b| matches!(b, b' '..=b'~' | b'\t' | b'\n'))
    {
        return Err("/etc/nsswitch.conf has an unexpected byte".to_string());
    }
    let Some(home) = home_of(uid, &read("/etc/passwd")?)? else {
        if !children_can_be_awaited(&status) {
            return Err(format!(
                "{GETENT} is not asked, since SIGCHLD is blocked or ignored"
            ));
        }
        return home_from_getent(uid);
    };
    if !passwd_decides(&nss) {
        return Err("/etc/nsswitch.conf does not name /etc/passwd as the first source".to_string());
    }
    Ok(home)
}

/// Check the files stock finds without an argument. Return the account name
/// for HTSJDK's default without a second lookup or a second getent process.
fn surroundings(cwd: Option<&Path>, targets: &mut Targets) -> Result<Vec<u8>, String> {
    let cwd = cwd.ok_or("the path of the working directory is not known")?;
    for f in HOTSPOT_FILES {
        let p = cwd.join(f);
        absent(&p, "the JVM prints a warning")?;
        targets.lookups.push(p);
    }
    let account = home().map_err(|e| format!("the JVM's home directory is not known: {e}"))?;
    for f in CLOUD_FILES {
        let p = account.home.join(f);
        absent(&p, "stock's cloud library reads it")?;
        targets.lookups.push(p);
    }
    Ok(account.name)
}

/// HTSJDK 5.0.0 IOUtil.getDefaultTmpDir (375-380). The pinned JVM reports
/// /tmp without the option, even with TMPDIR set. Routing admits at most one
/// such option (an absolute plain path), and no override of user.name.
fn default_tmp(inv: &Invocation<'_>, user: &[u8]) -> Result<String, String> {
    let user = std::str::from_utf8(user)
        .ok()
        .filter(|s| is_name(s) && s.bytes().all(|b| (0x20..0x7f).contains(&b)))
        .ok_or("the JVM's user name is not a plain name in printable ASCII")?;
    let base = jvm_tmp(inv);
    if base.ends_with(&format!("/{user}")) {
        Ok(base.to_string())
    } else {
        Ok(format!("{base}/{user}"))
    }
}

fn jvm_tmp<'a>(inv: &'a Invocation<'_>) -> &'a str {
    inv.jvm
        .iter()
        .find_map(|o| o.to_str()?.strip_prefix("-Djava.io.tmpdir="))
        .unwrap_or("/tmp")
}

/// The first absent entry under an existing directory. A dangling link
/// in a parent is ambiguous even when looking up the full path gives ENOENT.
fn first_missing(p: &Path) -> Result<Option<Ident>, String> {
    let mut absent = None;
    for step in p.ancestors() {
        let parent = if step.as_os_str().is_empty() {
            Path::new(".")
        } else {
            step
        };
        match std::fs::symlink_metadata(parent) {
            Ok(_) => {
                let Some(name) = absent else {
                    return Ok(None);
                };
                let (dev, ino) = directory_id(parent)?;
                return Ok(Some(Ident::New(dev, ino, name)));
            }
            Err(e) if e.kind() == io::ErrorKind::NotFound => {
                absent = Some(
                    step.file_name()
                        .and_then(OsStr::to_str)
                        .ok_or("unknown name")?
                        .to_owned(),
                );
            }
            Err(e) => return Err(unknown(e)),
        }
    }
    Err("has no existing ancestor".into())
}

impl Targets {
    // Known files (including derived outputs and missing companions)
    // already have an identified parent. An absent record cannot be an
    // ancestor of those parents. Implicit lookups and temporary directories
    // can have missing parents: compare the first absent component too.
    fn check_record(&self, out: &OsStr, cwd: Option<&Path>) -> Result<(), String> {
        let unknown = "does not name a new file in an identifiable directory";
        let path = out.to_str().ok_or(unknown)?;
        if resolve(Path::new(out), cwd).map_err(|_| unknown)?.is_some() {
            return Err("already exists".into());
        }
        let record = identify(path).map_err(|_| unknown)?;
        let Ident::New(dev, ino, _) = &record else {
            return Err("already exists".into());
        };
        let dir = (*dev, *ino);
        if self.absent.contains(&record) {
            return Err("overlaps a tool file".into());
        }
        if self.tree.dirs.contains(&dir) {
            return Err("is in an input tree".into());
        }
        if self.made.iter().any(|(id, _)| *id == dir) {
            return Err("is in a directory of generated files".into());
        }
        for p in &self.lookups {
            if first_missing(p).map_err(|_| unknown)?.as_ref() == Some(&record) {
                return Err("overlaps a startup lookup".into());
            }
        }
        for p in &self.temporary {
            match first_missing(p).map_err(|_| unknown)? {
                Some(first) if first == record => return Err("overlaps a temporary path".into()),
                None if directory_id(p).map_err(|_| unknown)? == dir => {
                    return Err("is in a temporary directory".into());
                }
                _ => {}
            }
        }
        Ok(())
    }

    /// CommandLineProgram.parseArgs (345-365) calls mkdirs if needed, then
    /// setReadable and setWritable on the final path, following links. Never
    /// assume that any of those calls will fail, even on a read-only file.
    fn check_tmp(&self, value: &str, inv: &Invocation<'_>) -> Result<(), String> {
        let cwd = inv.cwd;
        let p = Path::new(value);
        self.tree.outside(p, true)?;
        if let Some(resolved) = resolve(p, cwd)? {
            let dir = locate(p).map_err(unknown)?;
            let m = dir.metadata().map_err(unknown)?;
            if !m.is_dir() {
                return Err("is not a directory".to_string());
            }
            if std::fs::read_link(fd_path(&dir)).map_err(unknown)? != resolved {
                return Err("changed while it was examined".to_string());
            }
            if m.mode() & 0o666 != 0o666 && self.writers.contains(&(m.dev(), m.ino())) {
                return Err("can change permissions on an output directory".to_string());
            }
            return Ok(());
        }

        // Walk back over absent entries only. A dangling link is an entry,
        // even when it is in the middle of the spelling. Never shorten '..'.
        // Once the first missing name is known, deeper names cannot clash:
        // every protected name already has an existing parent.
        let mut ancestor = p;
        while !ancestor.as_os_str().is_empty() {
            match std::fs::symlink_metadata(ancestor) {
                Ok(_) => break,
                Err(e) if e.kind() == io::ErrorKind::NotFound => {}
                Err(e) => return Err(unknown(e)),
            }
            ancestor = ancestor.parent().ok_or("has no existing ancestor")?;
        }
        let parent = if ancestor.as_os_str().is_empty() {
            Path::new(".")
        } else {
            ancestor
        };
        let real = resolve(parent, cwd)?.ok_or("has an unresolved link")?;
        // In stock runs, mkdirs through a link to an undecodable directory
        // created a differently spelled ancestor. Do not predict that spelling.
        let text = real.to_str().ok_or("has a non-UTF-8 ancestor")?;
        if !text.is_ascii() && !routing::jvm_charset_is_utf8(inv.env) {
            return Err("has a non-ASCII ancestor outside a UTF-8 locale".to_string());
        }
        // Plain TMP_DIR arguments and JVM options exclude dotted components.
        let suffix = p
            .strip_prefix(ancestor)
            .map_err(|_| "has no clear ancestor")?;
        let Some(Component::Normal(first)) = suffix.components().next() else {
            return Err("has no plain directory name".to_string());
        };
        let name = first.to_str().ok_or("has a non-UTF-8 directory name")?;
        let (dev, ino) = directory_id(parent)?;
        let candidate = Ident::New(dev, ino, name.to_string());
        if self.absent.contains(&candidate)
            || self
                .made
                .iter()
                .any(|(dir, made)| *dir == (dev, ino) && made.could_be(first))
        {
            return Err(format!(
                "can make {name} where the command looks for a file"
            ));
        }
        Ok(())
    }
}

// Unpacked size of com/intel/gkl/native/libgkl_compression.so in the pinned
// Picard jar. NativeLibraryLoader copies the resource before System.load.
// One failed copy can change both diagnostics and the bytes of later writes.
const GKL_BYTES: u64 = 703_576;

/// Linux /proc/pid/limits. Require a single complete row. Check the soft
/// limit, even if the hard one is high.
fn soft_limit(limits: &str, prefix: &str, units: &str) -> Option<u64> {
    let mut rows = limits.lines().filter_map(|line| line.strip_prefix(prefix));
    let (Some(row), None) = (rows.next(), rows.next()) else {
        return None;
    };
    let mut fields = row.split_ascii_whitespace();
    let parse = |s: &str| match s {
        "unlimited" => Some(u64::MAX),
        _ if s.bytes().all(|b| b.is_ascii_digit()) => s.parse::<u64>().ok(),
        _ => None,
    };
    let soft = parse(fields.next()?)?;
    let hard = parse(fields.next()?)?;
    (soft <= hard && fields.next()? == units && fields.next().is_none()).then_some(soft)
}

fn check_limits() -> Result<(), &'static str> {
    const DESCRIPTORS: &str = "open-file soft limit is unknown or below 256";
    let Ok(limits) = std::fs::read_to_string("/proc/self/limits") else {
        return Err(DESCRIPTORS);
    };
    if soft_limit(&limits, "Max open files ", "files").is_none_or(|n| n < 256) {
        return Err(DESCRIPTORS);
    }
    if soft_limit(&limits, "Max file size ", "bytes").is_none_or(|n| n < GKL_BYTES) {
        return Err("file-size soft limit is unknown or below 703576 bytes for GKL");
    }
    Ok(())
}

/// Match the actual mount of the opened directory, including bind mounts.
/// A directory can be searchable on a noexec filesystem. Neither its mode
/// nor the device number tells us whether a library can be loaded there.
fn gkl_mount(dir: &File) -> Option<bool> {
    let info = std::fs::read_to_string(format!("/proc/self/fdinfo/{}", dir.as_raw_fd())).ok()?;
    let id = info.lines().find_map(|s| s.strip_prefix("mnt_id:"))?.trim();
    let mounts = std::fs::read("/proc/self/mountinfo").ok()?;
    let text = String::from_utf8_lossy(&mounts);
    let row = text
        .lines()
        .find(|line| line.split_ascii_whitespace().next() == Some(id))?;
    let options = row.split_ascii_whitespace().nth(5)?;
    Some(
        options.split(',').any(|s| s == "rw")
            && !options.split(',').any(|s| matches!(s, "noexec" | "ro")),
    )
}

/// The available blocks, fundamental block size and free inodes, as reported
/// by stat -f. Reserve one directory block and inode per missing component.
fn gkl_space(dir: &Path, missing: u64) -> Option<bool> {
    let out = Command::new("/usr/bin/stat")
        .env_clear()
        .args(["-f", "-c", "%a %S %d", "--"])
        .arg(dir)
        .output()
        .ok()?;
    if !out.status.success() || !out.stderr.is_empty() {
        return None;
    }
    let mut fields = std::str::from_utf8(&out.stdout)
        .ok()?
        .split_ascii_whitespace();
    let mut number = || fields.next()?.parse::<u64>().ok();
    let (blocks, size, inodes) = (number()?, number()?, number()?);
    if fields.next().is_some() || size == 0 {
        return None;
    }
    Some(inodes > missing && blocks.saturating_sub(missing) >= GKL_BYTES.div_ceil(size))
}

/// CommandLineProgram.parseArgs sets java.io.tmpdir in order. On Temurin
/// 17.0.21.1 the extracted files were observed in the last TMP_DIR, or
/// IOUtil's default. check_tmp has already excluded dangling links. Inspect
/// the nearest existing directory without creating a probe file or assuming
/// that Picard can change permissions. This is a snapshot, not a reservation.
fn check_gkl(temp: &Path, inv: &Invocation<'_>) -> Result<(), &'static str> {
    #[cfg(target_arch = "x86_64")]
    let supported = std::is_x86_feature_detected!("avx");
    #[cfg(not(target_arch = "x86_64"))]
    let supported = false;
    if !supported {
        return Err("cannot establish x86-64 AVX support for GKL");
    }
    const UNKNOWN: &str = "cannot establish a usable temporary directory for GKL";
    let absolute = if temp.is_absolute() {
        temp.to_owned()
    } else {
        inv.cwd.ok_or(UNKNOWN)?.join(temp)
    };
    // Leave room for a slash, the generated basename and a terminating NUL.
    if absolute.as_os_str().len() > 4096 - 64 {
        return Err("temporary path is too long for GKL");
    }
    let mut dir = absolute.as_path();
    let mut missing = 0;
    let handle = loop {
        match locate(dir) {
            Ok(f) => break f,
            Err(e) if e.kind() == io::ErrorKind::NotFound => {
                missing += 1;
                dir = dir.parent().ok_or(UNKNOWN)?;
            }
            Err(_) => return Err(UNKNOWN),
        }
    };
    if !handle.metadata().is_ok_and(|m| m.is_dir()) {
        return Err(UNKNOWN);
    }
    if !gkl_mount(&handle).ok_or(UNKNOWN)? {
        return Err("temporary filesystem is read-only or noexec for GKL");
    }
    let status = std::fs::read_to_string("/proc/self/status").map_err(|_| UNKNOWN)?;
    let mask = status
        .lines()
        .find_map(|line| line.strip_prefix("Umask:"))
        .and_then(|s| u32::from_str_radix(s.trim(), 8).ok())
        .ok_or(UNKNOWN)?;
    if mask & 0o600 != 0 || (missing != 0 && mask & 0o100 != 0) {
        return Err("umask can prevent GKL extraction");
    }
    if !children_can_be_awaited(&status) {
        return Err("cannot wait for GKL temporary directory checks");
    }
    let access = Command::new("/usr/bin/test")
        .env_clear()
        .arg("-w")
        .arg(dir)
        .arg("-a")
        .arg("-x")
        .arg(dir)
        .output()
        .map_err(|_| UNKNOWN)?;
    if !access.status.success() || !access.stdout.is_empty() || !access.stderr.is_empty() {
        return Err("cannot establish write and search access to the GKL temporary directory");
    }
    if !gkl_space(dir, missing).ok_or(UNKNOWN)? {
        return Err("insufficient temporary space or inodes for GKL");
    }
    Ok(())
}

/// Ask the system locale utility, without PATH lookup or private locale
/// data. A charmap alone is insufficient: glibc can print UTF-8 and also
/// diagnose a failed LC_ALL, in which case the pinned JVM starts in ASCII.
/// Only the launcher does this installation check, never the in-JVM recheck.
fn installed_utf8(inv: &Invocation<'_>) -> bool {
    if !std::fs::read_to_string("/proc/self/status").is_ok_and(|s| children_can_be_awaited(&s)) {
        return false;
    }
    let mut probe = Command::new("/usr/bin/locale");
    probe.env_clear();
    for (key, value) in inv.env {
        if key == "LANG" || key.as_encoded_bytes().starts_with(b"LC_") {
            probe.env(key, value);
        }
    }
    probe
        .arg("charmap")
        .output()
        .is_ok_and(|out| out.status.success() && out.stderr.is_empty() && out.stdout == b"UTF-8\n")
}

/// Check the files, the surroundings and every temporary directory before
/// returning the accepted targets to the caller. Repeated entries need no simulation:
/// they can only add the same directories or request the same permissions.
pub fn run(
    table: &Table,
    rule: &Rule,
    args: &[Arg],
    inv: &Invocation<'_>,
) -> Result<Targets, String> {
    let why = |e: String| format!("preflight of rule {}: {e}", rule.id);
    let mut targets =
        check_files(table, rule, args, inv.cwd, record_path(inv).is_some()).map_err(why)?;
    let user = surroundings(inv.cwd, &mut targets)?;
    check_limits()?;
    if routing::needs_utf8_probe(rule, inv.env) && !installed_utf8(inv) {
        return Err(why(
            "cannot establish an installed UTF-8 locale for text I/O".into(),
        ));
    }
    // Libraries can extract files under the initial property before Picard
    // visits even the first explicit TMP_DIR.
    targets
        .tree
        .outside(Path::new(jvm_tmp(inv)), true)
        .map_err(why)?;
    targets.temporary.push(jvm_tmp(inv).into());
    let mut last = None;
    for arg in args.iter().filter(|a| a.name == "TMP_DIR") {
        last = Some(Path::new(&arg.value));
        targets.temporary.push(arg.value.clone().into());
        targets
            .check_tmp(&arg.value, inv)
            .map_err(|e| why(format!("TMP_DIR={} {e}", arg.value)))?;
    }
    if let Some(dir) = last {
        check_gkl(dir, inv)?;
    } else {
        let temp = default_tmp(inv, &user).map_err(why)?;
        targets
            .check_tmp(&temp, inv)
            .map_err(|e| why(format!("default TMP_DIR={temp} {e}")))?;
        check_gkl(Path::new(&temp), inv)?;
        targets.temporary.push(temp.into());
    }
    // USE_JDK_DEFLATER can also extract libjlibdeflate under the initial
    // property, even with a usable explicit TMP_DIR. A failure changes the
    // compression backend. Keep the same conservative limits for both.
    if args
        .iter()
        .any(|a| a.name == "USE_JDK_DEFLATER" && a.value.eq_ignore_ascii_case("true"))
    {
        let base = Path::new(jvm_tmp(inv));
        resolve(base, inv.cwd).map_err(why)?;
        check_gkl(base, inv)?;
    }
    Ok(targets)
}

// Preserve output-path conflict checks without linking the historical JVM records.
pub(crate) const PROVENANCE_OUT_ENV: &str = "RUPICARD_PROVENANCE_OUT";

fn record_path<'a>(inv: &'a Invocation<'_>) -> Option<&'a OsStr> {
    inv.env
        .iter()
        .find(|(k, _)| k == PROVENANCE_OUT_ENV)
        .map(|(_, v)| v.as_os_str())
}

/// The launcher's whole decision on one table: the token rules, then the
/// preflight of the rule that admits the invocation, including the files
/// stock finds by itself. Failure ends the search. No later rule is tried.
/// A record conflict is a usage error. Treating it as a miss would write
/// a refusal to exactly the name we must leave alone.
pub fn admit(table: &Table, inv: &Invocation<'_>, min_state: State) -> Result<Evaluation, String> {
    let evaluation = routing::evaluate(table, inv, min_state);
    if let Evaluation::Matched(rule, args) = &evaluation {
        let targets = match run(table, rule, args, inv) {
            Ok(targets) => targets,
            Err(e) => return Ok(Evaluation::NoMatch(e)),
        };
        if let Some(out) = record_path(inv) {
            targets.check_record(out, inv.cwd)?;
        }
        if let Some(check) = targets.header_check {
            let can_wait = std::fs::read_to_string("/proc/self/status")
                .is_ok_and(|s| children_can_be_awaited(&s));
            if !can_wait {
                return Ok(Evaluation::NoMatch("cannot wait for header helper".into()));
            }
            if let Err(e) = precheck::run(check, &table.tool, args, &targets.headers) {
                return Ok(Evaluation::NoMatch(format!(
                    "preflight of rule {}: {}: {e}",
                    rule.id,
                    check.as_str()
                )));
            }
        }
    }
    Ok(evaluation)
}

#[cfg(test)]
#[test]
fn sharing_memory_does_not_open_device_paths() {
    for name in [
        "/dev",
        "/dev/null",
        "/dev/shmX",
        "/dev/shm/../null",
        "/proc/self",
        "/sys",
    ] {
        assert!(!routing::is_plain_path(name, None), "{name}");
        assert!(resolve(Path::new(name), None).is_err(), "{name}");
    }
    assert!(routing::is_plain_path("/dev/shm/sample.bam", None));
    assert!(routing::is_plain_path(
        "sample.bam",
        Some(Path::new("/dev/shm"))
    ));
}

#[cfg(test)]
#[test]
fn follow_links_under_shm_but_recheck_the_target() {
    let shm = Path::new("/dev/shm");
    if !shm.is_dir() {
        return;
    }
    let dir = shm.join(format!("rupicard-shm-test-{}", std::process::id()));
    std::fs::create_dir(&dir).unwrap();
    let link = dir.join("link");
    std::os::unix::fs::symlink("/dev/null", &link).unwrap();
    let result = resolve(&link, None);
    std::fs::remove_file(link).unwrap();
    std::fs::remove_dir(dir).unwrap();
    assert!(result.is_err());
}
