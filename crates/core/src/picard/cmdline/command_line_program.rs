//! Port of `picard/cmdline/CommandLineProgram.java` (owner: S0C).

use rupicard_boundary::wire::JavaString;

use super::command_line_syntax_translater::CommandLineSyntaxTranslater;
use crate::picard::util::r_executor;

const PROPERTY_USE_LEGACY_PARSER: &str = "picard.useLegacyParser";
const PROPERTY_CONVERT_LEGACY_COMMAND_LINE: &str = "picard.convertCommandLine";

/// `SYNTAX_TRANSITION_URL`.
pub const SYNTAX_TRANSITION_URL: &str = "https://github.com/broadinstitute/picard/wiki/Command-Line-Syntax-Transition-For-Users-(Pre-Transition)";

/// Build the diagnostic on UTF-16 units so the original adapter can also
/// preserve unpaired surrogates. No formatting or splitting service is needed.
pub(super) fn legacy_syntax_note(tool: &JavaString, argv: &[JavaString]) -> JavaString {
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
    text.extend_from_slice(tool.units());
    for arg in CommandLineSyntaxTranslater::convertPicardStyleToPosixStyle(argv) {
        text.push(u16::from(b' '));
        text.extend_from_slice(arg.units());
    }
    text.extend("\n**********\n\n".encode_utf16());
    JavaString(text)
}

const PACKAGES_WITH_WEB_DOCUMENTATION: [&str; 1] = ["picard"];

/// Errors from standalone tools carry a cause without a JVM token.
pub type NativeResult<T> = Result<T, Box<dyn std::error::Error>>;

/// Common runtime settings applied by Picard before the selected tool runs.
pub fn configure_native(policy: &str, compression: i32) -> NativeResult<()> {
    configure_native_options(policy, compression, false)
}

fn configure_native_options(
    policy: &str,
    compression: i32,
    install_intel_inflater: bool,
) -> NativeResult<()> {
    use ruhtsjdk::htsjdk::samtools::{
        SamReaderFactory, ValidationStringency,
        util::{BlockCompressedOutputStream, IOUtil},
    };
    BlockCompressedOutputStream::setDefaultCompressionLevel(compression)
        .map_err(|err| format!("java.lang.IllegalArgumentException: {err}"))?;
    IOUtil::setCompressionLevel(compression)?;
    use ruhtsjdk::htsjdk::variant::variantcontext::writer::{Options, VariantContextWriterBuilder};
    // The command-line entry point configures the process defaults before
    // individual tools decide whether to retain or clear writer options.
    if policy != "STRICT" {
        VariantContextWriterBuilder::setDefaultOption(Options::ALLOW_MISSING_FIELDS_IN_HEADER);
    }
    // Rebuilding the default reader captures the current inflater. Like
    // Picard, USE_JDK_INFLATER skips installation and leaves any factory
    // installed by an earlier command in this process in place.
    let policy = ValidationStringency::valueOf(policy)?;
    if install_intel_inflater {
        use ruhtsjdk::htsjdk::samtools::util::{BlockGunzipper, zip::InflaterFactory};
        BlockGunzipper::setDefaultInflaterFactory(InflaterFactory::forIntelCompatibility())?;
    }
    SamReaderFactory::setDefaultValidationStringency(policy);
    Ok(())
}

pub fn local_path(raw: &str) -> NativeResult<std::path::PathBuf> {
    use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
    if raw.starts_with("file:") {
        Ok(HtsPath::new(raw)?.toPath()?.to_owned())
    } else {
        Ok(raw.into())
    }
}

/// Preserve Picard's output checks and avoid destroying an input through a
/// relative path, a hard link or a symlink.
pub fn check_files(inputs: &[&str], output: Option<&str>) -> NativeResult<()> {
    use ruhtsjdk::htsjdk::samtools::util::IOUtil;
    for path in inputs {
        IOUtil::assertFileIsReadable(path)?;
    }
    if let Some(path) = output {
        IOUtil::assertFileIsWritable(path)?;
        check_output_alias(inputs, path)?;
    }
    Ok(())
}

// Block copying opens sidecars during the copy, not before the BAM.
// Keep input alias protection independent of the writer's error timing.
pub(crate) fn check_output_alias(inputs: &[&str], path: &str) -> NativeResult<()> {
    use std::os::unix::fs::MetadataExt;
    if let Ok(out) = std::fs::metadata(path) {
        for input in inputs {
            let src = std::fs::metadata(input)?;
            if (out.dev(), out.ino()) == (src.dev(), src.ino()) {
                return Err("Input and output cannot be the same file.".into());
            }
        }
    }
    Ok(())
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

pub fn parse_native_double(value: &str) -> NativeResult<f64> {
    use rupicard_jdk::java::lang::{double::parseDouble, j_str::JStr};
    Ok(parseDouble(&JStr::from(value)).map_err(|_| format!("For input string: {value:?}"))?)
}
pub use rupicard_jdk::java::io::file::file_name as native_file_name;
#[doc(hidden)]
pub use rupicard_jdk::java::util::date::date_string_at as native_date_text;
pub fn parse_native_long(value: &str) -> Option<i64> {
    use rupicard_jdk::java::lang::{j_str::JStr, long::parseLong};
    parseLong(&JStr::from(value)).ok()
}
pub fn parse_native_integer(value: &str) -> Option<i32> {
    use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
    parseInt(&JStr::from(value)).ok()
}
pub fn native_double_text(v: f64) -> String {
    rupicard_jdk::java::lang::double::toString(v)
}

// Standalone lifecycle shared by the Rust dispatcher and embedded tools.
use super::argumentcollections::{
    optional_reference_argument_collection::OptionalReferenceArgumentCollection,
    reference_argument_collection::{ReferenceArgumentCollection, new_path},
    required_reference_argument_collection::RequiredReferenceArgumentCollection,
};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMFileWriterFactory, SAMFileWriterImpl, SAMProgramRecord,
    metrics::{MetricHeader, MetricHistogramKey, MetricsFile},
    util::{IOUtil, Log, LogLevel},
};
use std::{cell::Cell, path::PathBuf, rc::Rc, time::SystemTime};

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
    gatk: bool,
    pub convert: bool,
}
impl ParserSession {
    pub fn with_properties(force: Option<&str>, convert: Option<&str>) -> Self {
        Self {
            legacy: Rc::new(Cell::new(force.map(|v| v.eq_ignore_ascii_case("true")))),
            cmm_child_legacy: Rc::default(),
            gatk: false,
            convert: convert == Some("true"),
        }
    }
    /// The GATK host calls Picard instanceMain directly with Barclay enabled.
    pub fn gatk() -> Self {
        Self {
            gatk: true,
            ..Self::with_properties(Some("false"), None)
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

pub struct ParsedLaunch {
    pub command: String,
    pub run: bool,
    pub reference: Option<String>,
    pub tmp: Vec<PathBuf>,
    pub level: String,
    pub policy: String,
    pub compression: i32,
    pub max_records: Option<i32>,
    pub index: bool,
    pub md5: bool,
}
impl Default for ParsedLaunch {
    fn default() -> Self {
        Self {
            command: String::new(),
            run: true,
            reference: None,
            tmp: Vec::new(),
            level: "INFO".into(),
            policy: "STRICT".into(),
            compression: 5,
            max_records: Some(SAMFileWriterImpl::getDefaultMaxRecordsInRam()),
            index: false,
            md5: false,
        }
    }
}

#[allow(non_snake_case)]
pub trait NativeProgram {
    fn doWork(&mut self, state: &CommandLineProgram) -> NativeResult<i32>;
    fn requiresReference(&self) -> bool {
        false
    }
    /// Return the parsed USE_JDK_INFLATER option before configuring SAM readers.
    fn use_jdk_inflater(&self) -> bool {
        false
    }
    fn parse_options(&mut self, parser: ParserKind, argv: &[String]) -> NativeResult<ParsedLaunch>;
    fn customCommandLineValidation(
        &mut self,
        _state: &CommandLineProgram,
    ) -> NativeResult<Option<Vec<String>>> {
        Ok(None)
    }
    fn usage(&self) -> NativeResult<String> {
        Ok(String::new())
    }
}

pub enum ReferenceArguments {
    Required(RequiredReferenceArgumentCollection),
    Optional(OptionalReferenceArgumentCollection),
}

pub struct CommandLineProgram {
    pub name: String,
    pub session: ParserSession,
    parser: Cell<Option<ParserKind>>,
    pub args: ParsedLaunch,
    pub reference: ReferenceArguments,
    pub reference_file: Option<PathBuf>,
    pub temp_dir: Option<PathBuf>,
    pub started: Option<SystemTime>,
    command: Option<String>,
    headers: Vec<MetricHeader>,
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
            parser: Cell::new(None),
            args: ParsedLaunch::default(),
            reference: Self::makeReferenceArgumentCollection(program),
            reference_file: None,
            temp_dir: None,
            started: None,
            command: None,
            headers: Vec::new(),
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
                eprintln!("{e}");
                std::process::exit(1)
            }
        }
    }
    pub fn instanceMain(
        &mut self,
        program: &mut impl NativeProgram,
        argv: &[String],
    ) -> NativeResult<i32> {
        let converted;
        let actual = if self.session.convert {
            let raw: Vec<_> = argv.iter().map(|s| JavaString::of(s)).collect();
            converted = CommandLineSyntaxTranslater::convertPicardStyleToPosixStyle(&raw)
                .iter()
                .map(|s| String::from_utf16(s.units()))
                .collect::<Result<Vec<_>, _>>()?;
            converted.as_slice()
        } else {
            if self.session.gatk {
                // getCommandLineParserForArgs performs the second syntax check.
                super::command_line_syntax_translater::report_entry(&self.name, argv);
            } else {
                super::command_line_syntax_translater::report_syntax(&self.name, argv);
            }
            argv
        };
        if !self.parseArgs(program, actual)? {
            return Ok(1);
        }
        let started = SystemTime::now();
        self.started = Some(started);
        let headers = crate::picard::analysis::collect_quality_yield_metrics::metrics_file(
            &self.args.command,
            started,
        )?;
        self.headers.extend_from_slice(headers.getHeaders());
        Log::setGlobalLogLevel(LogLevel::valueOf(&self.args.level)?);
        configure_native_options(
            &self.args.policy,
            self.args.compression,
            !program.use_jdk_inflater(),
        )?;
        if let Some(n) = self.args.max_records {
            SAMFileWriterImpl::setDefaultMaxRecordsInRam(n)
        }
        let _restore = WriterDefaults(
            SAMFileWriterFactory::getDefaultCreateIndexWhileWriting(),
            SAMFileWriterFactory::getDefaultCreateMd5File(),
        );
        if self.args.index {
            SAMFileWriterFactory::setDefaultCreateIndexWhileWriting(true);
        }
        if self.args.md5 {
            SAMFileWriterFactory::setDefaultCreateMd5File(true);
        }
        let _cmm_parser = if self.simple_name() == "CollectMultipleMetrics" {
            if self.getCommandLineParser() == ParserKind::Legacy {
                self.session.cmm_child_legacy.set(true);
            }
            Some(RestoreCmmParser(
                CMM_CHILD_PARSER.replace(Some(self.session.cmm_child_legacy.clone())),
            ))
        } else {
            None
        };
        program.doWork(self)
    }
    // File.mkdirs first tries the exact path. When a missing component
    // precedes "..", it retries on the canonical path, without creating
    // the skipped component. Later operations still use the original path.
    pub(crate) fn create_tmp_directory(path: &std::path::Path) {
        if path.exists() {
            return;
        }
        if path
            .components()
            .any(|part| part == std::path::Component::ParentDir)
        {
            if std::fs::create_dir(path).is_err()
                && path.to_str().is_some()
                && let Ok(canonical) = IOUtil::getFullCanonicalPath(path)
                && !canonical.is_empty()
            {
                let _ = std::fs::create_dir_all(canonical);
            }
        } else {
            let _ = std::fs::create_dir_all(path);
        }
    }
    /// File.mkdirs, setReadable(true, false), and setWritable(true, false).
    /// Picard also updates existing targets. Only the leaf is changed, and
    /// each failed operation is ignored until a later use of the path.
    fn prepare_tmp_dir(path: &std::path::Path) {
        Self::create_tmp_directory(path);
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            for bits in [0o444, 0o222] {
                if let Ok(metadata) = std::fs::metadata(path) {
                    let mut permissions = metadata.permissions();
                    permissions.set_mode(permissions.mode() | bits);
                    let _ = std::fs::set_permissions(path, permissions);
                }
            }
        }
        #[cfg(windows)]
        if let Ok(metadata) = std::fs::metadata(path) {
            let mut permissions = metadata.permissions();
            permissions.set_readonly(false);
            let _ = std::fs::set_permissions(path, permissions);
        }
    }
    pub fn parseArgs(
        &mut self,
        program: &mut impl NativeProgram,
        argv: &[String],
    ) -> NativeResult<bool> {
        let kind = self.getCommandLineParserForArgs(argv);
        self.args = program.parse_options(kind, argv)?;
        self.command = Some(self.args.command.clone());
        if !self.args.run {
            return Ok(false);
        }
        let path = self
            .args
            .reference
            .as_deref()
            .map(|s| new_path(Some(s)))
            .transpose()
            .map_err(|e| e.class)?;
        self.reference_file = match &mut self.reference {
            ReferenceArguments::Required(r) => {
                r.REFERENCE_SEQUENCE = path;
                r.getReferenceFile()
            }
            ReferenceArguments::Optional(r) => {
                r.REFERENCE_SEQUENCE = path;
                r.getReferenceFile()
            }
        }
        .map_err(|e| e.class)?;
        if self.args.tmp.is_empty() {
            self.args.tmp.push(IOUtil::getDefaultTmpDir());
        }
        for p in &self.args.tmp {
            Self::prepare_tmp_dir(p);
            self.temp_dir = Some(std::path::absolute(p)?);
        }
        if let Some(errors) = program.customCommandLineValidation(self)? {
            eprint!("{}", program.usage()?);
            for error in errors {
                eprintln!("{error}");
            }
            return Ok(false);
        }
        Ok(true)
    }
    pub fn getMetricsFile<K: MetricHistogramKey>(&self) -> MetricsFile<K> {
        let mut file = MetricsFile::new();
        for h in &self.headers {
            file.addHeader(h.clone());
        }
        file
    }
    pub fn getStandardUsagePreamble(&self) -> String {
        match self.getCommandLineParser() {
            ParserKind::Legacy => {
                // Barclay includes the fragment separator. Picard's static
                // class overload builds its documentation URL without it.
                let short = self.simple_name();
                let mut text = format!("USAGE: {short} [options]\n\n");
                if Self::hasWebDocumentation(&self.name) {
                    text.push_str(&format!("Documentation: http://broadinstitute.github.io/picard/command-line-overview.html#{short}\n\n"));
                }
                text
            }
            ParserKind::Modern => format!("USAGE: {} [arguments]\n\n", self.simple_name()),
        }
    }
    pub fn getCommandLineParserForArgs(&mut self, argv: &[String]) -> ParserKind {
        let args: Vec<_> = argv.iter().map(|v| JavaString::of(v)).collect();
        if CommandLineSyntaxTranslater::isLegacyPicardStyle(&args) {
            self.session.legacy.set(Some(true));
            self.parser.set(Some(ParserKind::Legacy));
        }
        self.getCommandLineParser()
    }
    pub fn getCommandLineParser(&self) -> ParserKind {
        if let Some(p) = self.parser.get() {
            return p;
        }
        let p = if self.useLegacyParser() {
            ParserKind::Legacy
        } else {
            ParserKind::Modern
        };
        self.parser.set(Some(p));
        p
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
        let legacy = self.getCommandLineParser() == ParserKind::Legacy;
        NativeCommandLine {
            name: self.simple_name(),
            command: self.getCommandLine().unwrap_or(""),
            legacy,
        }
        .getVersion()
    }
    pub fn getCommandLine(&self) -> Option<&str> {
        self.command.as_deref()
    }
    pub fn setDefaultHeaders(&mut self, headers: &[MetricHeader]) {
        self.headers.clear();
        self.headers.extend_from_slice(headers);
    }
    pub fn getPGRecord(&self, header: &SAMFileHeader) -> SAMProgramRecord {
        let legacy = self.getCommandLineParser() == ParserKind::Legacy;
        let mut record = NativeCommandLine {
            name: self.simple_name(),
            command: self.getCommandLine().unwrap_or(""),
            legacy,
        }
        .getPGRecord(header);
        if self.command.is_none() {
            record.setCommandLine(None)
        }
        record
    }
    pub fn getDefaultHeaders(&self) -> &[MetricHeader] {
        &self.headers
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
        use rupicard_jdk::java::lang::j_str::JStr;
        if !has_chart_output {
            return Ok(true);
        }
        match r_executor::RExecutor::default().executeFromClasspath(
            Some(&JStr::from("picard/analysis/checkRInstallation.R")),
            Some(&[]),
        ) {
            Ok(_) => Ok(true),
            Err(e) if e.class() == "htsjdk.samtools.SAMException" => Ok(false),
            Err(e) => Err(e.class().into()),
        }
    }
}

#[cfg(test)]
mod tests {
    #[cfg(unix)]
    use super::CommandLineProgram;
    #[cfg(unix)]
    use std::fs;
    #[cfg(unix)]
    use std::os::unix::fs::{DirBuilderExt, PermissionsExt, symlink};

    #[test]
    #[cfg(unix)]
    fn tmp_dir_changes_only_the_final_target() -> std::io::Result<()> {
        let root = std::env::temp_dir().join(format!("rupicard-tmp-test-{}", std::process::id()));
        fs::DirBuilder::new().mode(0o700).create(&root)?;
        let mode = |p: &std::path::Path| fs::metadata(p).unwrap().permissions().mode() & 0o7777;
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
}
