//! Port of `picard/cmdline/CommandLineProgram.java` (owner: S0C): the life of
//! a command from its argument list to its exit status.
//!
//! [`CommandLineProgram::instanceMain`] chooses the parser, parses the
//! arguments, applies the settings that hold for the whole process and calls
//! the command's `doWork`. A command implements [`NativeProgram`].

use super::argumentcollections::{
    optional_reference_argument_collection::OptionalReferenceArgumentCollection,
    reference_argument_collection::{ReferenceArgumentCollection, from_file, new_path},
    required_reference_argument_collection::RequiredReferenceArgumentCollection,
};
use super::command_line_syntax_translater::CommandLineSyntaxTranslater;
use crate::helpers::exceptions::{self, illegal_argument};
use crate::{
    helpers::{
        args_schema::{caller_arguments, legacy_caller_arguments},
        arguments::Arguments,
        lifecycle::{self, SystemErr, err_print, err_println, log4j_warning},
    },
    picard::util::r_executor,
};
pub use ruhtsjdk::htsjdk::samtools::{metrics::MetricsFile, util::LogLevel};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMFileHeader, SAMFileWriterFactory, SAMFileWriterImpl, SAMProgramRecord, SamReaderFactory,
        ValidationStringency,
        metrics::{MetricHeader, MetricHistogramKey, StringHeader},
        util::{
            BlockCompressedOutputStream, BlockGunzipper, IOUtil, Iso8601Date, Log,
            zip::{DeflaterFactory, InflaterFactory},
        },
    },
    variant::variantcontext::writer::{Options, VariantContextWriterBuilder},
};
use rupicard_barclay::command_line_parsers::{
    CommandLineArgumentParser, CommandLineParser, CommandLineParserOptions, FieldClass,
    LegacyCommandLineArgumentParser, isCommandLineException,
};
use rupicard_jdk::java::{lang::j_str::JStr, util::date};
use std::{
    cell::Cell,
    collections::HashSet,
    ffi::OsString,
    fs::Metadata,
    os::unix::fs::{MetadataExt, PermissionsExt},
    path::{Path, PathBuf},
    rc::Rc,
    sync::atomic::{AtomicBool, Ordering},
    time::SystemTime,
};

const PROPERTY_USE_LEGACY_PARSER: &str = "picard.useLegacyParser";
const PROPERTY_CONVERT_LEGACY_COMMAND_LINE: &str = "picard.convertCommandLine";

/// `SYNTAX_TRANSITION_URL`.
pub const SYNTAX_TRANSITION_URL: &str = "https://github.com/broadinstitute/picard/wiki/Command-Line-Syntax-Transition-For-Users-(Pre-Transition)";

/// The note that Picard logs when the arguments use the legacy syntax.
pub(super) fn legacy_syntax_note(tool: &JStr, argv: &[JStr]) -> JStr {
    let lines = [
        "",
        "",
        "********** NOTE: Picard's command line syntax is changing.",
        "**********",
        "********** For more information, please see:",
        "********** ",
        SYNTAX_TRANSITION_URL,
        "**********",
        "********** The command line looks like this in the new syntax:",
        "**********",
        "**********    ",
    ];
    let mut text: Vec<u16> = lines.join("\n").encode_utf16().collect();
    text.extend_from_slice(tool.as_units());
    for arg in CommandLineSyntaxTranslater::convertPicardStyleToPosixStyle(argv) {
        text.push(u16::from(b' '));
        text.extend_from_slice(arg.as_units());
    }
    text.extend("\n**********\n\n".encode_utf16());
    JStr::from_units(text)
}

const PACKAGES_WITH_WEB_DOCUMENTATION: [&str; 1] = ["picard"];

/// Result of a command. An error ends the program with status 1.
pub type NativeResult<T> = Result<T, Box<dyn std::error::Error>>;

fn null(message: &str) -> Box<dyn std::error::Error> {
    Box::new(exceptions::error("java.lang.NullPointerException", message))
}
/// The value of a `Boolean` field where Java unboxes it.
fn unboxed(value: Option<bool>, field: &str) -> NativeResult<bool> {
    value.ok_or_else(|| {
        null(&format!(
            r#"Cannot invoke "java.lang.Boolean.booleanValue()" because "this.{field}" is null"#
        ))
    })
}

/// Java compares the scheme of a URI without regard to case.
pub fn is_file_uri(raw: &str) -> bool {
    raw.get(..5)
        .is_some_and(|scheme| scheme.eq_ignore_ascii_case("file:"))
}

pub fn local_path(raw: &str) -> NativeResult<PathBuf> {
    use ruhtsjdk::htsjdk::{
        io::{HtsPath, IOPath},
        samtools::util::IOUtil,
    };
    // File and Path both drop repeated and trailing slashes.
    if is_file_uri(raw) {
        Ok(IOUtil::filePath(HtsPath::new(raw)?.toPath()?))
    } else {
        Ok(IOUtil::filePath(raw))
    }
}

/// `IOUtil.getPath`. Picard takes the name of a local file for a URI here and refuses
/// a space and some other characters. RuPicard accepts every name: only text that
/// begins with a scheme is a URI. See "Picard fails, RuPicard succeeds" in
/// docs/KNOWN-CONDITIONS.md.
pub fn any_path(raw: &str) -> Result<PathBuf, ruhtsjdk::htsjdk::samtools::util::IOUtilError> {
    use ruhtsjdk::htsjdk::samtools::util::IOUtil;
    let scheme = raw.split_once(':').is_some_and(|(name, _)| {
        name.starts_with(|c: char| c.is_ascii_alphabetic())
            && name
                .chars()
                .all(|c| c.is_ascii_alphanumeric() || "+-.".contains(c))
    });
    if scheme {
        IOUtil::getPath(raw)
    } else {
        Ok(IOUtil::filePath(raw))
    }
}

/// `IOUtil.getPaths`, see [`any_path`].
pub fn any_paths(
    raw: &[impl AsRef<str>],
) -> Result<Vec<PathBuf>, ruhtsjdk::htsjdk::samtools::util::IOUtilError> {
    raw.iter().map(|name| any_path(name.as_ref())).collect()
}

/// Preserve Picard's output checks and avoid destroying an input through a
/// relative path, a hard link or a symlink.
pub fn check_files(inputs: &[&str], output: Option<&str>) -> NativeResult<()> {
    for path in inputs {
        IOUtil::assertFileIsReadable(path)?;
    }
    if let Some(path) = output {
        IOUtil::assertFileIsWritable(path)?;
        refuse_input(inputs, path)?;
    }
    Ok(())
}

/// The directory of `new File(name, child)`: for an empty name that is the root directory.
pub fn parent_of_files(name: &str) -> &str {
    if name.is_empty() { "/" } else { name }
}

/// The directory in which a command makes its files, after Picard's check. HTSJDK takes an empty
/// name for the working directory there.
pub fn writable_directory(name: &str) -> NativeResult<&str> {
    if name.is_empty() {
        IOUtil::assertDirectoryIsWritable(std::env::current_dir()?)?;
    } else {
        IOUtil::assertDirectoryIsWritable(name)?;
    }
    Ok(parent_of_files(name))
}

/// The same checks for inputs that Picard has read to the end when it opens OUTPUT. It then
/// replaces such an input and says nothing. RuPicard does the same, with a warning.
pub fn check_files_read_before(inputs: &[&str], output: &str) -> NativeResult<()> {
    check_files(inputs, None)?;
    IOUtil::assertFileIsWritable(output)?;
    warn_if_replaced(inputs, output);
    Ok(())
}
pub fn warn_if_replaced(inputs: impl IntoIterator<Item = impl AsRef<Path>>, output: &str) {
    if is_one_of(inputs, output) {
        warn_of_file("The output replaces an input, the file ", output);
    }
}
/// Whether the command itself has warned of a file that two names share.
static WARNED: AtomicBool = AtomicBool::new(false);
fn warn_of_file(text: &str, file: &str) {
    WARNED.store(true, Ordering::Relaxed);
    Log::getInstance("CommandLineProgram").warn([text, file]);
}
const SHARED: &str = "Two outputs have the same name and overwrite each other: ";

/// The names of files among the arguments of a command, of which two can name one file. If the
/// command writes such a file, it replaces an input or writes two outputs over each other. Picard
/// says nothing then.
pub struct SharedFiles<'a> {
    names: Vec<&'a str>,
    before: Vec<(&'a str, FileState)>,
    inputs: Vec<(&'a str, FileState)>,
}
/// The file and the time of its last change.
type FileState = (FileId, i64, i64);
fn file_state(name: &str) -> Option<FileState> {
    let file = files(name.as_ref()).find(Metadata::is_file)?;
    Some((file_id(&file), file.mtime(), file.mtime_nsec()))
}
impl<'a> SharedFiles<'a> {
    /// Takes the fields with the names. A command can also replace the file of an argument by one
    /// whose name it makes itself. Seen are inputs, by the name of the field, and files that are
    /// named like one beside the file of another argument.
    pub fn new(names: impl Iterator<Item = (&'a str, &'a str)>) -> Self {
        let names: Vec<_> = names.collect();
        let beside: HashSet<_> = names
            .iter()
            .flat_map(|(_, name)| Self::beside(name))
            .filter_map(|name| file_state(&name))
            .map(|state| state.0)
            .collect();
        let inputs = names.iter().filter_map(|&(field, name)| {
            let state = file_state(name)?;
            let beside = beside.contains(&state.0) && !field.contains("OUTPUT");
            // RevertSam reads its OUTPUT_MAP and writes beside the files that it names.
            let input = field.ends_with("INPUT") || field == "OUTPUT_MAP";
            (beside || input).then_some((name, state))
        });
        let inputs = inputs.collect();
        let mut names: Vec<_> = names.into_iter().map(|(_, name)| name).collect();
        names.sort_unstable();
        let before = Self::shared(&names);
        Self {
            names,
            before,
            inputs,
        }
    }
    /// The names of the files that commands write beside `output`.
    fn beside(output: &str) -> impl Iterator<Item = String> {
        let added = [".md5", ".bai", ".idx", ".tbi"].map(|end| format!("{output}{end}"));
        let stem = output.rsplit_once('.').map(|(stem, _)| stem);
        let replaced = stem.map(|stem| [".bai", ".reads"].map(|end| format!("{stem}{end}")));
        added.into_iter().chain(replaced.into_iter().flatten())
    }
    /// The files with two names among `names`, by the second one.
    fn shared(names: &[&'a str]) -> Vec<(&'a str, FileState)> {
        let mut seen = HashSet::new();
        let states = names.iter().filter_map(|&name| {
            let state = file_state(name)?;
            (!seen.insert(state.0)).then_some((name, state))
        });
        states.collect()
    }
    /// Looks at the files again after the work, unless the command has warned itself.
    pub fn warn_if_written(&self) {
        if WARNED.load(Ordering::Relaxed) {
            return;
        }
        for (name, state) in Self::shared(&self.names) {
            match self.before.iter().find(|(before, _)| *before == name) {
                Some((_, before)) if *before == state => (),
                Some(_) => warn_of_file(
                    "Two arguments name the same file, and the command has replaced it: ",
                    name,
                ),
                None => warn_of_file(SHARED, name),
            }
        }
        if WARNED.load(Ordering::Relaxed) {
            return;
        }
        for (name, before) in self.inputs.iter().chain(&self.before) {
            match file_state(name) {
                Some(state) if state == *before => (),
                Some(_) => warn_of_file(
                    "A file named in the arguments has changed while the command ran: ",
                    name,
                ),
                None => warn_of_file(
                    "The command has deleted a file named twice or an input: ",
                    name,
                ),
            }
        }
    }
}
/// The command replaces its input on purpose, so that nobody is warned.
pub fn replaces_input() {
    WARNED.store(true, Ordering::Relaxed);
}

/// Fails if `output` is one of the inputs: opening it would destroy that file, as Picard does.
/// Links and other spellings of a path are recognized. A device or a pipe loses nothing.
pub fn refuse_input(
    inputs: impl IntoIterator<Item = impl AsRef<Path>>,
    output: impl AsRef<Path>,
) -> NativeResult<()> {
    if is_one_of(inputs, output) {
        let message = "Input and output cannot be the same file.";
        return Err(exceptions::illegal_argument(message).into());
    }
    Ok(())
}

/// The outputs of a command in the order in which it opens them. Two of them can be one file, if
/// two arguments name it, or if Picard makes one name for two read groups, libraries or barcodes.
/// The writers then overwrite each other, and Picard says nothing.
#[derive(Default)]
pub struct OutputFiles {
    /// The names whose files are not in `files` yet: opening an output can create its file.
    names: Vec<PathBuf>,
    files: HashSet<FileId>,
    /// Where files are to be made: the directory and the name, behind all links.
    places: HashSet<(FileId, OsString)>,
    shared: bool,
}
impl OutputFiles {
    /// Call this before the command opens `output`. Warns if an earlier one is the same file. The
    /// earlier ones may be open already or not.
    pub fn add(&mut self, output: impl AsRef<Path>) {
        self.register(output.as_ref(), true);
    }

    /// Check a plan, including files that might never be opened. Only the
    /// actual sequence of opens is allowed to issue a warning.
    pub(crate) fn would_share(outputs: &[PathBuf]) -> bool {
        let mut files = Self::default();
        for output in outputs {
            files.register(output, false);
        }
        files.is_shared()
    }

    fn register(&mut self, output: &Path, warn: bool) {
        self.names.retain(|name| {
            let mut opened = files(name).map(|file| file_id(&file)).peekable();
            let missing = opened.peek().is_none();
            self.files.extend(opened);
            missing
        });
        let mut shared = files(output).filter(|file| self.files.contains(&file_id(file)));
        let shared = shared.next().map(|file| file.is_file());
        let place = paths(output).find_map(place);
        let shared = shared.or_else(|| self.places.contains(place.as_ref()?).then_some(true));
        self.places.extend(place);
        if let Some(regular) = shared {
            self.shared = true;
            // A pipe or a device keeps what both of them write.
            if warn && regular {
                warn_of_file(SHARED, &output.to_string_lossy());
            }
        }
        self.names.push(output.to_owned());
    }
    /// Whether two of the outputs are one file. A command that writes them at the same time must
    /// then `settle` a writer after each record. Otherwise the threads that compress the blocks
    /// decide which bytes remain.
    pub fn is_shared(&self) -> bool {
        self.shared
    }
}

fn is_one_of(inputs: impl IntoIterator<Item = impl AsRef<Path>>, output: impl AsRef<Path>) -> bool {
    let outputs: Vec<_> = files(output.as_ref())
        .filter(Metadata::is_file)
        .map(|file| file_id(&file))
        .collect();
    let mut inputs = inputs.into_iter();
    !outputs.is_empty()
        && inputs.any(|path| files(path.as_ref()).any(|file| outputs.contains(&file_id(&file))))
}

/// The device and the inode. Two names stand for the same file if these are equal, also with
/// links and other spellings of a path.
type FileId = (u64, u64);
fn file_id(file: &Metadata) -> FileId {
    (file.dev(), file.ino())
}
/// The directory and the name under which a file is made if `path` is opened for writing. None if
/// the file exists or cannot be made.
fn place(mut path: PathBuf) -> Option<(FileId, OsString)> {
    // Linux follows 40 links.
    for _ in 0..=40 {
        match std::fs::symlink_metadata(&path) {
            Ok(file) if file.is_symlink() => {
                let target = std::fs::read_link(&path).ok()?;
                path.pop();
                path.push(target);
            }
            Ok(_) => return None,
            Err(_) => {
                let name = path.file_name()?.to_owned();
                path.pop();
                path.push(".");
                return Some((file_id(&std::fs::metadata(path).ok()?), name));
            }
        }
    }
    None
}
/// The files that a command can open for the text of an argument, as far as they exist.
fn files(text: &Path) -> impl Iterator<Item = Metadata> {
    paths(text).filter_map(|path| std::fs::metadata(path).ok())
}
/// The text of an argument goes through the functions that open it: `new File` drops a slash at the
/// end, and an `HtsPath` or a URL can be a URI.
fn paths(text: &Path) -> impl Iterator<Item = PathBuf> {
    use ruhtsjdk::htsjdk::{
        io::{HtsPath, IOPath},
        samtools::util::IOUtil,
    };
    let uri = text.to_str().filter(|text| text.contains(':'));
    let uri = uri.and_then(|uri| HtsPath::new(uri).ok()?.toPath().ok().map(IOUtil::filePath));
    [Some(IOUtil::filePath(text)), uri].into_iter().flatten()
}

/// Program metadata carried by a native command's alignment output.
pub struct NativeCommandLine<'a> {
    pub name: &'a str,
    pub command: &'a str,
    pub legacy: bool,
}
#[allow(non_snake_case)]
impl NativeCommandLine<'_> {
    pub fn getVersion(&self) -> &'static str {
        if self.legacy {
            "3.5.0"
        } else {
            "Version:3.5.0"
        }
    }
    pub fn getPGRecord(
        &self,
        header: &ruhtsjdk::htsjdk::samtools::SAMFileHeader,
    ) -> ruhtsjdk::htsjdk::samtools::SAMProgramRecord {
        use ruhtsjdk::htsjdk::samtools::{PgIdGenerator, SAMProgramRecord};
        let mut record =
            SAMProgramRecord::new(PgIdGenerator::new(header).getNonCollidingId(self.name));
        record.setProgramName(Some(self.name));
        record.setCommandLine(Some(self.command));
        record.setProgramVersion(Some(self.getVersion()));
        record
    }
}

/// `Double.toString`.
pub fn native_double_text(v: f64) -> String {
    rupicard_jdk::java::lang::double::toString(v)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ParserKind {
    Legacy,
    Modern,
}

/// The original caches the choice of parser for the lifetime of the calling
/// application. Embedded programs can share a session without a process-wide
/// mutable parser or a Java system-property service.
#[derive(Clone, Default)]
pub struct ParserSession {
    legacy: Rc<Cell<Option<bool>>>,
    cmm_child_legacy: Rc<Cell<bool>>,
    pub convert: bool,
}
impl ParserSession {
    pub fn with_properties(force: Option<&str>, convert: Option<&str>) -> Self {
        Self {
            legacy: Rc::new(Cell::new(force.map(|v| v.eq_ignore_ascii_case("true")))),
            cmm_child_legacy: Rc::default(),
            convert: convert == Some("true"),
        }
    }
    pub fn environment() -> Self {
        Self::with_properties(
            std::env::var(PROPERTY_USE_LEGACY_PARSER).ok().as_deref(),
            std::env::var(PROPERTY_CONVERT_LEGACY_COMMAND_LINE)
                .ok()
                .as_deref(),
        )
    }
}

// Only the CMM call being dispatched owns this binding. Restore a surrounding
// launch even if a nested program fails or unwinds.
thread_local! {
    pub(in crate::picard) static CMM_CHILD_PARSER: std::cell::RefCell<Option<Rc<Cell<bool>>>> =
        const { std::cell::RefCell::new(None) };
}
struct RestoreCmmParser(Option<Rc<Cell<bool>>>);
impl Drop for RestoreCmmParser {
    fn drop(&mut self) {
        CMM_CHILD_PARSER.set(self.0.take());
    }
}

/// A command as `CommandLineProgram` sees it: the methods that a Java subclass overrides.
#[allow(non_snake_case)]
pub trait NativeProgram {
    fn doWork(&mut self, state: &CommandLineProgram) -> NativeResult<i32>;
    fn requiresReference(&self) -> bool {
        false
    }
    /// Takes over the values that the parser stored in the annotated fields.
    fn bind(
        &mut self,
        parser: &dyn CommandLineParser,
        state: &CommandLineProgram,
    ) -> NativeResult<()>;
    fn customCommandLineValidation(
        &mut self,
        _state: &CommandLineProgram,
    ) -> NativeResult<Option<Vec<String>>> {
        Ok(None)
    }
}

pub enum ReferenceArguments {
    Required(RequiredReferenceArgumentCollection),
    Optional(OptionalReferenceArgumentCollection),
}

/// The fields of the Java class keep their names. `None` is a given null.
#[allow(non_snake_case)]
pub struct CommandLineProgram {
    /// `getClass().getName()`.
    pub name: String,
    pub session: ParserSession,
    pub TMP_DIR: Vec<PathBuf>,
    pub VERBOSITY: Option<LogLevel>,
    pub QUIET: Option<bool>,
    pub VALIDATION_STRINGENCY: Option<ValidationStringency>,
    pub COMPRESSION_LEVEL: i32,
    pub MAX_RECORDS_IN_RAM: Option<i32>,
    pub CREATE_INDEX: Option<bool>,
    pub CREATE_MD5_FILE: bool,
    pub REFERENCE_SEQUENCE: Option<PathBuf>,
    pub USE_JDK_DEFLATER: Option<bool>,
    pub USE_JDK_INFLATER: Option<bool>,
    pub referenceSequence: ReferenceArguments,
    commandLineParser: Option<Box<dyn CommandLineParser>>,
    /// Which of the two parsers `commandLineParser` is.
    kind: Cell<Option<ParserKind>>,
    commandLine: Option<String>,
    defaultHeaders: Vec<MetricHeader>,
    /// `new Date()` at the start of the command.
    pub started: Option<SystemTime>,
    /// R scripts go to the last TMP_DIR, as Java sets `java.io.tmpdir`.
    scripts: Option<r_executor::ScriptDirectory>,
}
struct WriterDefaults(bool, bool);
impl Drop for WriterDefaults {
    fn drop(&mut self) {
        SAMFileWriterFactory::setDefaultCreateIndexWhileWriting(self.0);
        SAMFileWriterFactory::setDefaultCreateMd5File(self.1);
    }
}
#[allow(non_snake_case)]
impl CommandLineProgram {
    pub fn new(
        name: impl Into<String>,
        program: &impl NativeProgram,
        session: ParserSession,
    ) -> Self {
        Self {
            name: name.into(),
            session,
            TMP_DIR: Vec::new(),
            VERBOSITY: Some(LogLevel::INFO),
            QUIET: Some(false),
            VALIDATION_STRINGENCY: Some(ValidationStringency::STRICT),
            COMPRESSION_LEVEL: 5,
            MAX_RECORDS_IN_RAM: Some(SAMFileWriterImpl::getDefaultMaxRecordsInRam()),
            CREATE_INDEX: Some(false),
            CREATE_MD5_FILE: false,
            REFERENCE_SEQUENCE: None,
            USE_JDK_DEFLATER: Some(false),
            USE_JDK_INFLATER: Some(false),
            referenceSequence: Self::makeReferenceArgumentCollection(program),
            commandLineParser: None,
            kind: Cell::new(None),
            commandLine: None,
            defaultHeaders: Vec::new(),
            started: None,
            scripts: None,
        }
    }
    pub fn makeReferenceArgumentCollection(program: &impl NativeProgram) -> ReferenceArguments {
        if program.requiresReference() {
            ReferenceArguments::Required(RequiredReferenceArgumentCollection::default())
        } else {
            ReferenceArguments::Optional(OptionalReferenceArgumentCollection::default())
        }
    }
    pub fn instanceMainWithExit(&mut self, program: &mut impl NativeProgram, argv: &[String]) -> ! {
        match self.instanceMain(program, argv) {
            Ok(code) => std::process::exit(code),
            Err(e) => {
                err_println!("{e}");
                std::process::exit(1)
            }
        }
    }
    pub fn instanceMain(
        &mut self,
        program: &mut impl NativeProgram,
        argv: &[String],
    ) -> NativeResult<i32> {
        // Dates are printed in local time, also those which the readers normalize in headers.
        Iso8601Date::setDefaultTimezone(Some(date::offset_seconds));
        Iso8601Date::setDefaultTimezoneName(Some(date::zone_short_name));
        let raw: Vec<_> = argv.iter().map(JStr::from).collect();
        let converted;
        let mut actual = argv;
        if self.session.convert {
            converted = CommandLineSyntaxTranslater::convertPicardStyleToPosixStyle(&raw)
                .iter()
                .map(JStr::to_rust_string)
                .collect::<Result<Vec<_>, _>>()?;
            actual = &converted;
        } else if CommandLineSyntaxTranslater::isLegacyPicardStyle(&raw) {
            let note = legacy_syntax_note(&JStr::from(self.simple_name()), &raw);
            lifecycle::log(&self.name).info([note.to_string_lossy()]);
        }
        if !self.parseArgs(program, actual)? {
            return Ok(1);
        }
        let commandLine = self.commandLine.clone().unwrap_or_default();
        // Build the default headers
        let started = SystemTime::now();
        self.started = Some(started);
        let date = format!("Started on: {}", date::to_string(started));
        for text in [&commandLine, &date] {
            let header =
                StringHeader::withValue(text).map_err(|message| illegal_argument(&message))?;
            self.defaultHeaders.push(header.into());
        }
        if let Some(level) = self.VERBOSITY {
            Log::setGlobalLogLevel(level);
        }
        BlockCompressedOutputStream::setDefaultCompressionLevel(self.COMPRESSION_LEVEL)
            .map_err(|message| illegal_argument(&message))?;
        IOUtil::setCompressionLevel(self.COMPRESSION_LEVEL)?;
        if self.VALIDATION_STRINGENCY != Some(ValidationStringency::STRICT) {
            VariantContextWriterBuilder::setDefaultOption(Options::ALLOW_MISSING_FIELDS_IN_HEADER);
        }
        if let Some(n) = self.MAX_RECORDS_IN_RAM {
            SAMFileWriterImpl::setDefaultMaxRecordsInRam(n)
        }
        // The defaults return at the end, as in the finally block.
        let restore = WriterDefaults(
            SAMFileWriterFactory::getDefaultCreateIndexWhileWriting(),
            SAMFileWriterFactory::getDefaultCreateMd5File(),
        );
        if unboxed(self.CREATE_INDEX, "CREATE_INDEX")? {
            SAMFileWriterFactory::setDefaultCreateIndexWhileWriting(true);
        }
        if self.CREATE_MD5_FILE {
            SAMFileWriterFactory::setDefaultCreateMd5File(true);
        }
        // RuPicard has one library that compresses. This only chooses whether HTSJDK's message
        // about that library comes with the first BGZF file.
        if !unboxed(self.USE_JDK_DEFLATER, "USE_JDK_DEFLATER")? {
            BlockCompressedOutputStream::setDefaultDeflaterFactory(DeflaterFactory::intel())?;
        }
        // The two inflaters of Picard accept different damaged BGZF blocks and report the others in
        // their own words.
        if !unboxed(self.USE_JDK_INFLATER, "USE_JDK_INFLATER")? {
            BlockGunzipper::setDefaultInflaterFactory(InflaterFactory::intel())?;
        }
        // HTSJDK takes a null here and rejects it when it reads a SAM header.
        SamReaderFactory::setDefaultValidationStringency(self.VALIDATION_STRINGENCY);
        let quiet = unboxed(self.QUIET, "QUIET")?;
        if !quiet {
            err_println!("{}", lifecycle::command_line(&commandLine));
            if let Some(line) = lifecycle::executing_as(self.getVersion()) {
                err_println!("{line}");
            }
        }
        let _cmm_parser = if self.simple_name() == "CollectMultipleMetrics" {
            if self.kind.get() == Some(ParserKind::Legacy) {
                self.session.cmm_child_legacy.set(true);
            }
            Some(RestoreCmmParser(
                CMM_CHILD_PARSER.replace(Some(self.session.cmm_child_legacy.clone())),
            ))
        } else {
            None
        };
        // Java stores a null level, and the first message of the command fails.
        let result = match self.VERBOSITY {
            Some(_) => program.doWork(self),
            None => Err(null(
                r#"Cannot invoke "htsjdk.samtools.util.Log$LogLevel.ordinal()" because "htsjdk.samtools.util.Log.globalLogLevel" is null"#,
            )),
        };
        drop(restore);
        if !quiet {
            err_println!("{}", lifecycle::done(&self.name, started));
            if !matches!(result, Ok(0)) && Self::hasWebDocumentation(&self.name) {
                err_println!("{}", Self::getFaqLink());
            }
        }
        result
    }
    pub fn parseArgs(
        &mut self,
        program: &mut impl NativeProgram,
        argv: &[String],
    ) -> NativeResult<bool> {
        self.getCommandLineParserForArgs(argv)?;
        let mut parser = self.commandLineParser.take().ok_or("No parser")?;
        let ret = match parser.parseArguments(&mut SystemErr, argv) {
            Err(e) if isCommandLineException(&e) => {
                err_println!("{}", parser.usage(true, false)?);
                let message = e.getMessage().map(|m| m.to_string_lossy());
                err_println!("{}", message.as_deref().unwrap_or("null"));
                false
            }
            result => result?,
        };
        self.commandLine = Some(parser.getCommandLine());
        if ret {
            self.assign(&*parser)?;
            program.bind(&*parser, self)?;
        }
        self.commandLineParser = Some(parser);
        if !ret {
            return Ok(false);
        }
        self.TMP_DIR.iter().for_each(|f| Self::prepare_tmp_dir(f));
        let names: Vec<_> = self
            .TMP_DIR
            .iter()
            .map(|p| p.to_string_lossy().into())
            .collect();
        self.scripts = Some(r_executor::ScriptDirectory::for_command(&names));
        // An empty path is the working directory. Java neither creates nor changes it.
        for directory in &mut self.TMP_DIR {
            if directory.as_os_str().is_empty() {
                *directory = ".".into();
            }
        }
        if let Some(errors) = program.customCommandLineValidation(self)? {
            err_print!("{}", self.getCommandLineParser()?.usage(true, false)?);
            for error in errors {
                err_println!("{error}");
            }
            return Ok(false);
        }
        Ok(true)
    }
    /// Makes a TMP_DIR if it is missing, and lets everybody read and write it, also an old one.
    /// Failures are not checked. The command may not need the directory.
    fn prepare_tmp_dir(f: &Path) {
        if !f.exists() {
            let _ = std::fs::create_dir_all(f);
        }
        if let Ok(data) = f.metadata() {
            let mut mode = data.permissions();
            mode.set_mode(mode.mode() | 0o666);
            let _ = std::fs::set_permissions(f, mode);
        }
    }
    /// The parser of Java sets the fields of this class itself.
    fn assign(&mut self, parser: &dyn CommandLineParser) -> NativeResult<()> {
        let values = Arguments::new(parser);
        self.TMP_DIR = values.list("TMP_DIR")?;
        if self.TMP_DIR.is_empty() {
            self.TMP_DIR.push(IOUtil::getDefaultTmpDir());
        }
        self.VERBOSITY = values.constant("VERBOSITY", LogLevel::valueOf)?;
        self.VALIDATION_STRINGENCY =
            values.constant("VALIDATION_STRINGENCY", ValidationStringency::valueOf)?;
        self.QUIET = values.nullable("QUIET")?;
        self.COMPRESSION_LEVEL = values.get("COMPRESSION_LEVEL")?;
        self.MAX_RECORDS_IN_RAM = values.nullable("MAX_RECORDS_IN_RAM")?;
        self.CREATE_INDEX = values.nullable("CREATE_INDEX")?;
        self.CREATE_MD5_FILE = values.get("CREATE_MD5_FILE")?;
        self.USE_JDK_DEFLATER = values.nullable("USE_JDK_DEFLATER")?;
        self.USE_JDK_INFLATER = values.nullable("USE_JDK_INFLATER")?;
        // Three commands name the argument REFERENCE. Two of them declare it as a File, which is
        // always local, and read it themselves.
        let fields = parser.getFields();
        let reference = fields.iter().find(|field| match &*field.name {
            "REFERENCE_SEQUENCE" => true,
            "REFERENCE" => matches!(field.class, FieldClass::Other(..)),
            _ => false,
        });
        let path = match reference.and_then(|field| Some((field, field.get()?.name()))) {
            None => None,
            // Also "http://x" is the name of a local file here.
            Some((field, raw)) if matches!(field.class, FieldClass::File) => {
                Some(from_file(Path::new(&raw))?)
            }
            Some((_, raw)) => Some(new_path(Some(&raw))?),
        };
        let path = match &mut self.referenceSequence {
            ReferenceArguments::Required(r) => {
                r.REFERENCE_SEQUENCE = path;
                r.getHtsPath()
            }
            ReferenceArguments::Optional(r) => {
                r.REFERENCE_SEQUENCE = path;
                r.getHtsPath()
            }
        }?;
        self.REFERENCE_SEQUENCE =
            OptionalReferenceArgumentCollection::getFileSafe(path.as_deref(), Some(&self.name))?;
        Ok(())
    }
    pub fn getMetricsFile<K: MetricHistogramKey>(&self) -> MetricsFile<K> {
        let mut file = MetricsFile::new();
        for h in &self.defaultHeaders {
            file.addHeader(h.clone());
        }
        file
    }
    pub fn getStandardUsagePreamble(&mut self) -> NativeResult<String> {
        Ok(self.getCommandLineParser()?.getStandardUsagePreamble())
    }
    /// Arguments in the legacy syntax select the legacy parser, whatever the property says.
    pub fn getCommandLineParserForArgs(
        &mut self,
        argv: &[String],
    ) -> NativeResult<&mut dyn CommandLineParser> {
        let args: Vec<_> = argv.iter().map(JStr::from).collect();
        if CommandLineSyntaxTranslater::isLegacyPicardStyle(&args) {
            self.session.legacy.set(Some(true));
            self.commandLineParser = None;
        }
        self.getCommandLineParser()
    }
    pub fn getCommandLineParser(&mut self) -> NativeResult<&mut dyn CommandLineParser> {
        if self.commandLineParser.is_none() {
            let parser: Box<dyn CommandLineParser> = if self.useLegacyParser() {
                self.kind.set(Some(ParserKind::Legacy));
                let caller = legacy_caller_arguments(self.simple_name())?;
                Box::new(LegacyCommandLineArgumentParser::new(caller, log4j_warning)?)
            } else {
                self.kind.set(Some(ParserKind::Modern));
                let caller = caller_arguments(self.simple_name())?;
                let append = [CommandLineParserOptions::APPEND_TO_COLLECTIONS];
                Box::new(CommandLineArgumentParser::new(
                    caller,
                    &append,
                    log4j_warning,
                )?)
            };
            self.commandLineParser = Some(parser);
        }
        Ok(self.commandLineParser.as_deref_mut().ok_or("No parser")?)
    }
    pub fn is_legacy(&self) -> bool {
        self.kind.get() == Some(ParserKind::Legacy)
    }
    pub fn useLegacyParser(&self) -> bool {
        let use_legacy = self.session.legacy.get().unwrap_or(false);
        self.session.legacy.set(Some(use_legacy));
        use_legacy
    }
    fn simple_name(&self) -> &str {
        self.name.rsplit(['.', '$']).next().unwrap_or(&self.name)
    }
    pub fn getVersion(&self) -> &'static str {
        self.native_command_line().getVersion()
    }
    fn native_command_line(&self) -> NativeCommandLine<'_> {
        NativeCommandLine {
            name: self.simple_name(),
            command: self.getCommandLine().unwrap_or_default(),
            legacy: self.is_legacy(),
        }
    }
    pub fn getCommandLine(&self) -> Option<&str> {
        self.commandLine.as_deref()
    }
    pub fn setDefaultHeaders(&mut self, headers: &[MetricHeader]) {
        self.defaultHeaders.clear();
        self.defaultHeaders.extend_from_slice(headers);
    }
    pub fn getPGRecord(&self, header: &SAMFileHeader) -> SAMProgramRecord {
        let mut record = self.native_command_line().getPGRecord(header);
        if self.commandLine.is_none() {
            record.setCommandLine(None)
        }
        record
    }
    pub fn getDefaultHeaders(&self) -> &[MetricHeader] {
        &self.defaultHeaders
    }
    pub fn getStandardUsagePreambleForClass(name: &str) -> String {
        let short = name.rsplit(['.', '$']).next().unwrap_or(name);
        let mut text = format!("USAGE: {short} [options]\n\n");
        if Self::hasWebDocumentation(name) {
            text.push_str(&format!("Documentation: http://broadinstitute.github.io/picard/command-line-overview.html{short}\n\n"));
        }
        text
    }
    pub fn hasWebDocumentation(name: &str) -> bool {
        name.rsplit_once('.').is_some_and(|(package, _)| {
            PACKAGES_WITH_WEB_DOCUMENTATION
                .iter()
                .any(|p| package.starts_with(p))
        })
    }
    pub fn getFaqLink() -> String {
        "To get help, see http://broadinstitute.github.io/picard/index.html#GettingHelp".to_string()
    }
    pub fn checkRInstallation(has_chart_output: bool) -> NativeResult<bool> {
        if !has_chart_output {
            return Ok(true);
        }
        match r_executor::RExecutor::default().executeFromClasspath(
            Some(&JStr::from("picard/analysis/checkRInstallation.R")),
            Some(&[]),
        ) {
            Ok(_) => Ok(true),
            Err(e) if exceptions::is_subclass(e.class(), "htsjdk.samtools.SAMException") => {
                Ok(false)
            }
            Err(e) => Err(e.class().into()),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{CommandLineProgram, OutputFiles};
    use std::{
        fs,
        os::unix::fs::{DirBuilderExt, PermissionsExt, symlink},
        path::Path,
    };

    /// Observed with Picard.
    #[test]
    fn tmp_dir_changes_only_the_final_target() -> std::io::Result<()> {
        let root = std::env::temp_dir().join(format!("rupicard-tmp-test-{}", std::process::id()));
        fs::DirBuilder::new().mode(0o700).create(&root)?;
        let mode = |p: &Path| fs::metadata(p).unwrap().permissions().mode() & 0o7777;
        let leaf = root.join("leaf");
        CommandLineProgram::prepare_tmp_dir(&leaf);
        assert_eq!(mode(&leaf) & 0o666, 0o666);
        fs::set_permissions(&leaf, fs::Permissions::from_mode(0o1710))?;
        let link = root.join("link");
        symlink(&leaf, &link)?;
        CommandLineProgram::prepare_tmp_dir(&link);
        assert_eq!(mode(&leaf), 0o1776);
        assert_eq!(mode(&root), 0o700);
        let file = root.join("ordinary-file");
        fs::write(&file, b"unchanged")?;
        fs::set_permissions(&file, fs::Permissions::from_mode(0o400))?;
        CommandLineProgram::prepare_tmp_dir(&file);
        assert_eq!(mode(&file), 0o666);
        CommandLineProgram::prepare_tmp_dir(&file.join("child"));
        assert_eq!(fs::read(file)?, b"unchanged");
        fs::remove_dir_all(root)
    }

    #[test]
    fn outputs_are_one_file_through_links_and_other_names() {
        let name = format!("rupicard-outputs-{}", std::process::id());
        let directory = std::env::temp_dir().join(name);
        fs::create_dir_all(directory.join("other")).unwrap();
        let path = |name: &str| directory.join(name);
        symlink(path("a"), path("link")).unwrap();
        symlink(&directory, path("directory")).unwrap();
        fs::write(path("old"), "").unwrap();
        fs::hard_link(path("old"), path("hard")).unwrap();
        // The command creates each file after its name was added.
        let shared = |names: &[&str]| {
            let mut files = OutputFiles::default();
            for name in names {
                files.add(path(name));
                fs::write(path(name), "text").unwrap();
            }
            let _ = fs::remove_file(path("a"));
            files.is_shared()
        };
        assert!(!shared(&["a", "b", "old"]));
        assert!(shared(&["a", "a"]));
        assert!(shared(&["a", "b", "link"]));
        assert!(shared(&["link", "a"]));
        assert!(shared(&["a", "b", "other/../a"]));
        assert!(shared(&["directory/a", "b", "a"]));
        assert!(shared(&["old", "hard"]));
        // One writer can open several files, after all of their names were added.
        let mut files = OutputFiles::default();
        files.add(path("a"));
        files.add(path("c"));
        assert!(!files.is_shared());
        fs::write(path("a"), "").unwrap();
        files.add(path("link"));
        assert!(files.is_shared());
        // None of them exists, as with the files of the tiles.
        fs::remove_file(path("a")).unwrap();
        symlink("directory/link", path("second")).unwrap();
        for (names, expected) in [
            (["link", "second"], true),
            (["second", "a"], true),
            (["other/../a", "link"], true),
            (["d", "d"], true),
            (["link", "other/a"], false),
            (["d", "none/d"], false),
        ] {
            let mut files = OutputFiles::default();
            names.iter().for_each(|name| files.add(path(name)));
            assert_eq!(files.is_shared(), expected, "{names:?}");
        }
        fs::remove_dir_all(&directory).unwrap();
    }
}
