//! Port of `picard/cmdline/CommandLineProgram.java` (owner: S0C): the
//! command-line template as runtime operations (PLAN-v1 3.3, PLAN-v2 M5).
//!
//! [`instance_main`] is `instanceMain`: Rust decides, and every fact that
//! reaches an output (parsing, usage text, the command line, dates, host,
//! memory, versions, the HTSJDK and GKL global state, logging, printing)
//! comes from Java through families 0 and 1, in stock order. Effects (prints,
//! log lines, global settings) are queued and replayed in order before the
//! next call, so a Throwable they raise surfaces before anything that stock
//! would run after it. Where stock changes how a Throwable is handled (the
//! edges of a `try`, the start and end of `doWork`) the queue is flushed, so
//! that it is attributed to the right side of the edge.
//!
//! The parsed arguments live in the stock tool object, the carrier: Barclay
//! fills it, and Rust reads its fields where stock reads them. A tool body
//! that changes a template field in `customCommandLineValidation` writes the
//! carrier; from the globals on, [`Clp::common`] holds the template's fields.

use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::token::Token;
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::arguments::{self, Handle, Parser, Target};
use rupicard_spi::runtime::{self, FileOp, Global, Stream};

use super::argumentcollections::reference_argument_collection;
use super::command_line_syntax_translater::CommandLineSyntaxTranslater;
use crate::picard::nio::path_provider;
use crate::picard::nio::picard_hts_path::PicardHtsPath;
use crate::picard::util::r_executor::{self, RService};

/// The class.
pub const CLASS: &str = "picard.cmdline.CommandLineProgram";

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

/// `MAX_ALLOWABLE_ONE_LINE_SUMMARY_LENGTH`.
pub const MAX_ALLOWABLE_ONE_LINE_SUMMARY_LENGTH: i32 = 120;

const PACKAGES_WITH_WEB_DOCUMENTATION: [&str; 1] = ["picard"];

const COMMAND_LINE_EXCEPTION: &str = "org.broadinstitute.barclay.argparser.CommandLineException";

/// A tool class: `getClass().getName()` and `getSimpleName()`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ToolClass {
    /// Binary name.
    pub name: JavaString,
    /// Simple name.
    pub simple_name: JavaString,
}

/// The template's phases, for the provenance record: each is reported when
/// the run reaches it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Phase {
    /// `instanceMain` entered: syntax detection and parsing.
    Parse,
    /// `customCommandLineValidation`.
    Validation,
    /// The global settings.
    Globals,
    /// The banner (also when `QUIET` suppresses it).
    Banner,
    /// `doWork` called.
    DoWorkEntered,
    /// `doWork` returned.
    DoWorkReturned(i32),
    /// `doWork` threw this class.
    DoWorkRaised(JavaString),
    /// `instanceMain` is leaving.
    Finally,
}

/// A tool's body: what a concrete `CommandLineProgram` adds to the template.
pub trait Program<T: Transport> {
    /// The private fields that this tool's families read in Java, such as
    /// [`runtime::VCF_CODEC_FIELDS`]. They are checked before the tool object
    /// is made, so nothing is open yet.
    fn reflected_fields(&self) -> &'static [runtime::Field] {
        &[]
    }

    /// `referenceSequence.getHtsPath()`. The default covers the two stock
    /// collections (Optional and Required); a tool whose
    /// `makeReferenceArgumentCollection` returns its own class overrides it.
    fn reference_hts_path(&mut self, clp: &mut Clp<'_, T>) -> Result<Option<PicardHtsPath>, Fault> {
        clp.standard_reference_hts_path()
    }

    /// `customCommandLineValidation()`: the messages, or None when valid
    /// (a message may be null).
    fn custom_command_line_validation(
        &mut self,
        _clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        Ok(None)
    }

    /// `doWork()`.
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault>;
}

/// Looks at the parser around `parseArguments`, before anything uses the
/// arguments: the routing rule's second look on the native route. A failure
/// ends the command as an internal error.
pub trait ParseCheck<T: Transport> {
    /// Just before `parseArguments`.
    fn before(&mut self, ch: &mut Channel<T>, parser: Handle) -> Result<(), Fault>;
    /// Just after `parseArguments` returned true.
    fn after(&mut self, ch: &mut Channel<T>, parser: Handle) -> Result<(), Fault>;
}

/// The template's own arguments, as stock reads them after validation.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CommonArguments {
    /// `VERBOSITY` (constant name).
    pub verbosity: String,
    /// `QUIET`.
    pub quiet: bool,
    /// `VALIDATION_STRINGENCY` (constant name).
    pub validation_stringency: String,
    /// `COMPRESSION_LEVEL`.
    pub compression_level: i32,
    /// `MAX_RECORDS_IN_RAM`, None for null.
    pub max_records_in_ram: Option<i32>,
    /// `CREATE_INDEX`.
    pub create_index: bool,
    /// `CREATE_MD5_FILE`.
    pub create_md5_file: bool,
    /// `USE_JDK_DEFLATER`.
    pub use_jdk_deflater: bool,
    /// `USE_JDK_INFLATER`.
    pub use_jdk_inflater: bool,
}

/// The template object during a run: the channel, the carrier, and the
/// template's fields.
pub struct Clp<'a, T: Transport> {
    /// The boundary.
    pub ch: &'a mut Channel<T>,
    /// The tool's class.
    pub class: ToolClass,
    /// The stock tool object (family 1 handle).
    pub carrier: Handle,
    parser: Option<Handle>,
    command_line: Option<JavaString>,
    /// `REFERENCE_SEQUENCE` as `File.getPath()`, after parsing.
    pub reference_sequence: Option<JavaString>,
    /// `TMP_DIR` as `File.getPath()` each, after parsing.
    pub tmp_dir: Vec<JavaString>,
    /// The template's arguments, from the globals on.
    pub common: Option<CommonArguments>,
    default_headers: Vec<JavaString>,
    check: Option<&'a mut dyn ParseCheck<T>>,
    phase: &'a mut dyn FnMut(&Phase),
}

/// `new PicardCommandLine().instanceMain(args)` from `program.instanceMain`
/// on: runs the template around `program` and returns the exit status. A
/// Throwable that stock leaves uncaught comes back as `Fault::Thrown`, after
/// the effects stock ran before it. `check` looks at the parsed arguments;
/// only a run that no routing rule admitted has none.
pub fn instance_main<T: Transport, P: Program<T> + ?Sized>(
    ch: &mut Channel<T>,
    class: ToolClass,
    carrier: Handle,
    program: &mut P,
    check: Option<&mut dyn ParseCheck<T>>,
    argv: &[JavaString],
    phase: &mut dyn FnMut(&Phase),
) -> Result<i32, Fault> {
    let mut clp = Clp {
        ch,
        class,
        carrier,
        parser: None,
        command_line: None,
        reference_sequence: None,
        tmp_dir: Vec::new(),
        common: None,
        default_headers: Vec::new(),
        check: check.map(|c| c as &mut dyn ParseCheck<T>),
        phase,
    };
    let r = clp.run(program, argv);
    // effects queued before an early return (usage, messages) run before
    // anything that follows the command
    let r = match clp.ch.flush() {
        Ok(()) => r,
        Err(Fault::Thrown(t)) => {
            if let Err(Fault::Thrown(old)) = &r {
                runtime::token_release(clp.ch, old.id)?;
            }
            Err(Fault::Thrown(t))
        }
        Err(f) => Err(f),
    };
    (clp.phase)(&Phase::Finally);
    r
}

/// `"[" + a + "] " + b` style concatenation.
fn concat(parts: &[&[u16]]) -> JavaString {
    let mut v = Vec::with_capacity(parts.iter().map(|p| p.len()).sum());
    for p in parts {
        v.extend_from_slice(p);
    }
    JavaString(v)
}

fn u(s: &str) -> Vec<u16> {
    s.encode_utf16().collect()
}

fn opt_value(s: Option<JavaString>) -> Value {
    s.map_or(Value::Null, Value::Str)
}

fn exact(s: &JavaString, what: &str) -> Result<String, Fault> {
    s.to_string_exact()
        .ok_or_else(|| Fault::Internal(format!("{what} has a lone surrogate")))
}

fn unsupported_null(field: &str) -> Fault {
    Fault::Internal(format!(
        "{field} is null: stock fails there with a NullPointerException the native route does not model"
    ))
}

impl<T: Transport> Clp<'_, T> {
    /// `getCommandLine()`.
    pub fn command_line(&self) -> Option<&JavaString> {
        self.command_line.as_ref()
    }

    /// The default metrics headers (`StringHeader` texts), in order.
    pub fn default_headers(&self) -> &[JavaString] {
        &self.default_headers
    }

    /// `getVersion()`: the parser's version (`Version:3.5.0` from the modern
    /// parser, `3.5.0` from the legacy one).
    pub fn version(&mut self) -> Result<Option<JavaString>, Fault> {
        let p = self.command_line_parser()?;
        arguments::version(self.ch, p)
    }

    /// A field of the carrier declared by `CommandLineProgram`.
    pub fn field(&mut self, name: &str) -> Result<Value, Fault> {
        arguments::field_get(self.ch, Target::Object(self.carrier), CLASS, name)
    }

    /// Assigns a field of the carrier declared by `CommandLineProgram`.
    pub fn set_field(&mut self, name: &str, value: &Value) -> Result<(), Fault> {
        arguments::field_set(self.ch, Target::Object(self.carrier), CLASS, name, value)
    }

    fn run<P: Program<T> + ?Sized>(
        &mut self,
        program: &mut P,
        argv: &[JavaString],
    ) -> Result<i32, Fault> {
        (self.phase)(&Phase::Parse);
        // instanceMain: the legacy conversion, or the note about it
        let convert = runtime::property(self.ch, PROPERTY_CONVERT_LEGACY_COMMAND_LINE)?;
        let converted;
        let actual: &[JavaString] = if convert.is_some_and(|v| v.eq_str("true")) {
            converted = CommandLineSyntaxTranslater::convertPicardStyleToPosixStyle(argv);
            &converted
        } else {
            if CommandLineSyntaxTranslater::isLegacyPicardStyle(argv) {
                self.legacy_note(argv)?;
            }
            argv
        };

        if !self.parse_args(program, actual)? {
            return Ok(1);
        }

        // the default headers
        let (start_millis, start_date) = runtime::now(self.ch)?;
        // a line feed in the command line raises here: such a command never
        // reaches doWork
        let started = concat(&[&u("Started on: "), start_date.units()]);
        let command_line = self.command_line.clone();
        runtime::string_headers(self.ch, &[command_line.as_ref(), Some(&started)])?;
        self.default_headers.extend(command_line);
        self.default_headers.push(started);

        (self.phase)(&Phase::Globals);
        let common = self.load_common()?;
        let defaults = self.set_globals(&common)?;
        self.common = Some(common.clone());

        (self.phase)(&Phase::Banner);
        if !common.quiet {
            self.banner()?;
        }

        // anything still queued belongs before doWork
        self.ch.flush()?;
        (self.phase)(&Phase::DoWorkEntered);
        let mut result = program.do_work(self);
        // effects of doWork that are still queued run inside it
        match self.ch.flush() {
            Ok(()) => {}
            Err(Fault::Thrown(t)) => {
                if let Err(Fault::Thrown(old)) = &result {
                    runtime::token_release(self.ch, old.id)?;
                }
                result = Err(Fault::Thrown(t));
            }
            Err(f) => return Err(f),
        }
        let ret = match &result {
            Ok(c) => {
                (self.phase)(&Phase::DoWorkReturned(*c));
                *c
            }
            Err(Fault::Thrown(t)) => {
                (self.phase)(&Phase::DoWorkRaised(t.class().clone()));
                -1
            }
            Err(f) => return Err(f.clone()),
        };

        // finally: restore the defaults, then the done lines (whose
        // Throwables stock swallows)
        runtime::global(self.ch, &Global::CreateIndex(defaults.0))?;
        runtime::global(self.ch, &Global::CreateMd5(defaults.1))?;
        if let Err(f) = self.ch.flush() {
            if let (Fault::Thrown(_), Err(Fault::Thrown(old))) = (&f, &result) {
                runtime::token_release(self.ch, old.id)?;
            }
            return Err(f);
        }
        let quiet = self.common.as_ref().is_some_and(|c| c.quiet);
        if !quiet {
            match self.done_lines(start_millis, ret) {
                Ok(()) => {}
                Err(Fault::Thrown(t)) => runtime::token_release(self.ch, t.id)?,
                Err(f) => return Err(f),
            }
        }
        result
    }

    /// `Log.getInstance(getClass()).info(...)` of the syntax note.
    fn legacy_note(&mut self, argv: &[JavaString]) -> Result<(), Fault> {
        let info = legacy_syntax_note(&self.class.simple_name, argv);
        let class = exact(&self.class.name, "the tool class name")?;
        runtime::log(
            self.ch,
            &class,
            runtime::Level::Info,
            None,
            &[Value::Str(info)],
        )
    }

    /// `getCommandLineParserForArgs(argv)`.
    fn parser_for_args(&mut self, argv: &[JavaString]) -> Result<Handle, Fault> {
        let parser = if CommandLineSyntaxTranslater::isLegacyPicardStyle(argv) {
            arguments::field_set(
                self.ch,
                Target::Static,
                CLASS,
                "useLegacyParser",
                &Value::Bool(true),
            )?;
            let object = arguments::new_object(self.ch, "java.lang.Object")?;
            self.set_field("specialArgumentsCollection", &Value::Handle(object.0))?;
            runtime::release(self.ch, object.0)?;
            arguments::new_parser(self.ch, self.carrier, Parser::Legacy)?
        } else {
            self.command_line_parser()?
        };
        self.parser = Some(parser);
        Ok(parser)
    }

    /// `getCommandLineParser()`. The tool object may hold a parser already:
    /// one whose field initializer asks for the usage preamble (ViewSam) has
    /// it built during construction, over the fields as they were then, and
    /// stock parses with that one.
    pub fn command_line_parser(&mut self) -> Result<Handle, Fault> {
        if let Some(p) = self.parser {
            return Ok(p);
        }
        match self.field("commandLineParser")? {
            Value::Null => {}
            Value::Object { handle, .. } => {
                let p = Handle(handle);
                self.parser = Some(p);
                return Ok(p);
            }
            v => return Err(Fault::Internal(format!("commandLineParser is {v:?}"))),
        }
        let kind = if use_legacy_parser(self.ch)? {
            Parser::Legacy
        } else {
            Parser::Modern
        };
        let p = arguments::new_parser(self.ch, self.carrier, kind)?;
        self.parser = Some(p);
        Ok(p)
    }

    /// `parseArgs(argv)`: false when stock returns false (help, version, a
    /// parse error, failed validation).
    fn parse_args<P: Program<T> + ?Sized>(
        &mut self,
        program: &mut P,
        argv: &[JavaString],
    ) -> Result<bool, Fault> {
        let parser = self.parser_for_args(argv)?;
        if let Some(c) = self.check.as_deref_mut() {
            c.before(self.ch, parser)?;
        }
        let ok = match arguments::parse(self.ch, parser, argv) {
            Ok(b) => b,
            Err(Fault::Thrown(t)) => {
                if !runtime::token_instanceof(self.ch, t.id, COMMAND_LINE_EXCEPTION)? {
                    return Err(Fault::Thrown(t));
                }
                let usage = arguments::usage(self.ch, parser, true, false)?;
                runtime::println(self.ch, Stream::Err, &opt_value(usage))?;
                runtime::println(self.ch, Stream::Err, &opt_value(message(&t)))?;
                runtime::token_release(self.ch, t.id)?;
                false
            }
            Err(f) => return Err(f),
        };
        if ok && let Some(c) = self.check.as_deref_mut() {
            c.after(self.ch, parser)?;
        }
        self.command_line = arguments::command_line(self.ch, parser)?;
        if !ok {
            return Ok(false);
        }

        let path = program.reference_hts_path(self)?;
        let class = exact(&self.class.name, "the tool class name")?;
        self.reference_sequence =
            reference_argument_collection::get_file_safe(self.ch, path.as_ref(), &class)?;
        let file = self
            .reference_sequence
            .clone()
            .map_or(Value::Null, Value::File);
        self.set_field("REFERENCE_SEQUENCE", &file)?;

        self.set_up_tmp_dirs()?;

        (self.phase)(&Phase::Validation);
        if let Some(messages) = program.custom_command_line_validation(self)? {
            let usage = arguments::usage(self.ch, parser, true, false)?;
            runtime::print(self.ch, Stream::Err, &opt_value(usage))?;
            for m in messages {
                runtime::println(self.ch, Stream::Err, &opt_value(m))?;
            }
            return Ok(false);
        }
        Ok(true)
    }

    /// The TMP_DIR section of `parseArgs`: the default directory when none is
    /// given, then each directory made, opened to everyone, and made
    /// `java.io.tmpdir` (the last one wins). Results are ignored, as stock
    /// ignores them.
    fn set_up_tmp_dirs(&mut self) -> Result<(), Fault> {
        let mut dirs = Vec::new();
        match self.field("TMP_DIR")? {
            Value::Null => {}
            Value::List(v) => {
                for f in v {
                    match f {
                        Value::File(p) => dirs.push(p),
                        Value::Null => return Err(unsupported_null("a TMP_DIR element")),
                        v => return Err(Fault::Internal(format!("TMP_DIR element {v:?}"))),
                    }
                }
            }
            v => return Err(Fault::Internal(format!("TMP_DIR is {v:?}"))),
        }
        if dirs.is_empty() {
            dirs.push(runtime::default_tmp_dir(self.ch)?);
            let list = Value::List(dirs.iter().cloned().map(Value::File).collect());
            self.set_field("TMP_DIR", &list)?;
        }
        for d in &dirs {
            if !runtime::file_test(self.ch, FileOp::Exists, d)? {
                runtime::file_test(self.ch, FileOp::Mkdirs, d)?;
            }
            runtime::file_test(self.ch, FileOp::SetReadableAll, d)?;
            runtime::file_test(self.ch, FileOp::SetWritableAll, d)?;
            let abs = runtime::file_absolute_path(self.ch, d)?;
            let abs = exact(&abs, "the absolute path of a TMP_DIR")?;
            runtime::set_property(self.ch, "java.io.tmpdir", Some(&abs))?;
        }
        self.tmp_dir = dirs;
        Ok(())
    }

    /// `referenceSequence.getHtsPath()` of a tool whose collection class has a
    /// `File` field and only defines `getReferenceFile()`, which returns it:
    /// the interface's default method applies. For the tool's
    /// [`Program::reference_hts_path`].
    pub fn file_reference_hts_path(
        &mut self,
        collection_class: &str,
        field: &str,
    ) -> Result<Option<PicardHtsPath>, Fault> {
        let handle = match self.field("referenceSequence")? {
            Value::Object { handle, class } if class.eq_str(collection_class) => handle,
            v => return Err(Fault::Internal(format!("referenceSequence is {v:?}"))),
        };
        let target = Target::Object(Handle(handle));
        let file = match arguments::field_get(self.ch, target, collection_class, field)? {
            Value::Null => None,
            Value::File(f) => Some(f),
            v => return Err(Fault::Internal(format!("{field} is {v:?}"))),
        };
        runtime::release(self.ch, handle)?;
        reference_argument_collection::default_hts_path(self.ch, file.as_ref())
    }

    /// `referenceSequence.getHtsPath()` of the stock collections.
    fn standard_reference_hts_path(&mut self) -> Result<Option<PicardHtsPath>, Fault> {
        let (handle, class) = match self.field("referenceSequence")? {
            Value::Object { handle, class } => (handle, class),
            Value::Null => return Err(unsupported_null("referenceSequence")),
            v => return Err(Fault::Internal(format!("referenceSequence is {v:?}"))),
        };
        let path = reference_argument_collection::hts_path(self.ch, Handle(handle), &class)?;
        runtime::release(self.ch, handle)?;
        Ok(path)
    }

    /// Reads the template's argument fields from the carrier, as stock reads
    /// them once parsing and validation are done.
    pub fn load_common(&mut self) -> Result<CommonArguments, Fault> {
        let verbosity = self.enum_field("VERBOSITY")?;
        let quiet = self.bool_field("QUIET")?;
        let validation_stringency = self.enum_field("VALIDATION_STRINGENCY")?;
        let compression_level = match self.field("COMPRESSION_LEVEL")? {
            Value::Int(n) => n,
            v => return Err(Fault::Internal(format!("COMPRESSION_LEVEL is {v:?}"))),
        };
        let max_records_in_ram = match self.field("MAX_RECORDS_IN_RAM")? {
            Value::Int(n) => Some(n),
            Value::Null => None,
            v => return Err(Fault::Internal(format!("MAX_RECORDS_IN_RAM is {v:?}"))),
        };
        Ok(CommonArguments {
            verbosity,
            quiet,
            validation_stringency,
            compression_level,
            max_records_in_ram,
            create_index: self.bool_field("CREATE_INDEX")?,
            create_md5_file: self.bool_field("CREATE_MD5_FILE")?,
            use_jdk_deflater: self.bool_field("USE_JDK_DEFLATER")?,
            use_jdk_inflater: self.bool_field("USE_JDK_INFLATER")?,
        })
    }

    fn bool_field(&mut self, name: &str) -> Result<bool, Fault> {
        match self.field(name)? {
            Value::Bool(b) => Ok(b),
            Value::Null => Err(unsupported_null(name)),
            v => Err(Fault::Internal(format!("{name} is {v:?}"))),
        }
    }

    fn enum_field(&mut self, name: &str) -> Result<String, Fault> {
        match self.field(name)? {
            Value::Enum { name: n, .. } => exact(&n, name),
            Value::Null => Err(unsupported_null(name)),
            v => Err(Fault::Internal(format!("{name} is {v:?}"))),
        }
    }

    /// The global settings of `instanceMain`, in stock order. Answers the
    /// index and MD5 defaults that the finally block restores. Stock reads
    /// each default just before it may change it; neither setting touches the
    /// other, so one read of both before them sees the same values.
    fn set_globals(&mut self, c: &CommonArguments) -> Result<(bool, bool), Fault> {
        let ch = &mut *self.ch;
        runtime::global(ch, &Global::LogLevel(c.verbosity.clone()))?;
        runtime::global(ch, &Global::BgzfCompression(c.compression_level))?;
        runtime::global(ch, &Global::IoUtilCompression(c.compression_level))?;
        if c.validation_stringency != "STRICT" {
            runtime::global(
                ch,
                &Global::VcfDefaultOption("ALLOW_MISSING_FIELDS_IN_HEADER".to_string()),
            )?;
        }
        if let Some(n) = c.max_records_in_ram {
            runtime::global(ch, &Global::MaxRecordsInRam(n))?;
        }
        let defaults = runtime::index_md5_defaults(ch)?;
        if c.create_index {
            runtime::global(ch, &Global::CreateIndex(true))?;
        }
        if c.create_md5_file {
            runtime::global(ch, &Global::CreateMd5(true))?;
        }
        if !c.use_jdk_deflater {
            runtime::global(ch, &Global::IntelDeflater)?;
        }
        if !c.use_jdk_inflater {
            runtime::global(ch, &Global::IntelInflater)?;
        }
        runtime::global(
            ch,
            &Global::ValidationStringency(c.validation_stringency.clone()),
        )?;
        // before the banner's try block
        ch.flush()?;
        // GKL's inflater reports the actual length, LibdeflateInflater the
        // requested one. IntelInflaterFactory falls back to the latter.
        if !c.use_jdk_inflater && runtime::using_intel(ch)?.1 {
            crate::helpers::hts_records::use_intel_inflater()?;
        }
        Ok(defaults)
    }

    /// The two banner lines. The second one is a `try` that swallows every
    /// Exception (an unresolvable host name, for example).
    fn banner(&mut self) -> Result<(), Fault> {
        let (_, date) = runtime::now(self.ch)?;
        let command_line = self.command_line.clone();
        let first = concat(&[
            &u("["),
            date.units(),
            &u("] "),
            command_line.as_ref().map_or(&u("null")[..], |c| c.units()),
        ]);
        runtime::println(self.ch, Stream::Err, &Value::Str(first))?;
        self.ch.flush()?;
        match self.banner_environment() {
            Ok(()) => Ok(()),
            Err(Fault::Thrown(t)) => {
                if runtime::token_instanceof(self.ch, t.id, "java.lang.Exception")? {
                    runtime::token_release(self.ch, t.id)
                } else {
                    Err(Fault::Thrown(t))
                }
            }
            Err(f) => Err(f),
        }
    }

    fn banner_environment(&mut self) -> Result<(), Fault> {
        let providers = path_provider::banner(&path_provider::values());
        let (deflater, inflater) = runtime::using_intel(self.ch)?;
        let intel = |b: bool| Value::str(if b { "Intel" } else { "Jdk" });
        let (_, date) = runtime::now(self.ch)?;
        let mut args = vec![Value::Str(date)];
        args.push(opt_value(runtime::property(self.ch, "user.name")?));
        args.push(Value::Str(runtime::hostname(self.ch)?));
        for p in [
            "os.name",
            "os.version",
            "os.arch",
            "java.vm.name",
            "java.runtime.version",
        ] {
            args.push(opt_value(runtime::property(self.ch, p)?));
        }
        args.push(intel(deflater));
        args.push(intel(inflater));
        args.push(Value::Str(providers));
        args.push(opt_value(self.version()?));
        let msg = runtime::format(
            self.ch,
            "[%s] Executing as %s@%s on %s %s %s; %s %s; Deflater: %s; Inflater: %s; %s Picard version: %s",
            &args,
        )?;
        runtime::println(self.ch, Stream::Err, &Value::Str(msg))?;
        // still inside the try
        self.ch.flush()
    }

    /// The finally block's lines: date, elapsed minutes, total memory, and the
    /// help link when `doWork` did not return 0.
    fn done_lines(&mut self, start_millis: i64, ret: i32) -> Result<(), Fault> {
        let (end_millis, end_date) = runtime::now(self.ch)?;
        let elapsed_minutes = end_millis.wrapping_sub(start_millis) as f64 / (1000.0 * 60.0);
        let elapsed = runtime::decimal_format(self.ch, "#,##0.00", elapsed_minutes)?;
        let line = concat(&[
            &u("["),
            end_date.units(),
            &u("] "),
            self.class.name.units(),
            &u(" done. Elapsed time: "),
            elapsed.units(),
            &u(" minutes."),
        ]);
        runtime::println(self.ch, Stream::Err, &Value::Str(line))?;
        let total = runtime::memory(self.ch)?.total;
        runtime::println(
            self.ch,
            Stream::Err,
            &Value::str(&format!("Runtime.totalMemory()={total}")),
        )?;
        if ret != 0 && has_web_documentation(self.ch, &self.class.name)? {
            runtime::println(self.ch, Stream::Err, &Value::str(&faq_link()))?;
        }
        self.ch.flush()
    }
}

/// `e.getMessage()` of a token's Throwable.
fn message(t: &Token) -> Option<JavaString> {
    t.message().cloned()
}

/// `useLegacyParser()`: the static flag, read from the property once.
pub fn use_legacy_parser<T: Transport>(ch: &mut Channel<T>) -> Result<bool, Fault> {
    match arguments::field_get(ch, Target::Static, CLASS, "useLegacyParser")? {
        Value::Bool(b) => Ok(b),
        Value::Null => {
            // Boolean.parseBoolean: null or anything but "true" (ignoring
            // case) is false. Reached only if nothing constructed a tool yet:
            // the field initializers of every tool object read the property.
            let legacy = match runtime::property(ch, PROPERTY_USE_LEGACY_PARSER)? {
                None => false,
                Some(v) => v.to_string_lossy().eq_ignore_ascii_case("true"),
            };
            arguments::field_set(
                ch,
                Target::Static,
                CLASS,
                "useLegacyParser",
                &Value::Bool(legacy),
            )?;
            Ok(legacy)
        }
        v => Err(Fault::Internal(format!("useLegacyParser is {v:?}"))),
    }
}

/// `hasWebDocumentation(clazz)`, for a class that is loaded.
pub fn has_web_documentation<T: Transport>(
    ch: &mut Channel<T>,
    class: &JavaString,
) -> Result<bool, Fault> {
    let package = runtime::package_name(ch, class)?;
    Ok(PACKAGES_WITH_WEB_DOCUMENTATION
        .iter()
        .any(|p| package.units().starts_with(&u(p))))
}

/// `getFaqLink()`.
pub fn faq_link() -> String {
    "To get help, see http://broadinstitute.github.io/picard/index.html#GettingHelp".to_string()
}

/// The static `getStandardUsagePreamble(mainClass)`.
pub fn standard_usage_preamble<T: Transport>(
    ch: &mut Channel<T>,
    class: &ToolClass,
) -> Result<JavaString, Fault> {
    let simple = class.simple_name.units();
    let mut v = u("USAGE: ");
    v.extend_from_slice(simple);
    v.extend(u(" [options]\n\n"));
    if has_web_documentation(ch, &class.name)? {
        v.extend(u(
            "Documentation: http://broadinstitute.github.io/picard/command-line-overview.html",
        ));
        v.extend_from_slice(simple);
        v.extend(u("\n\n"));
    }
    Ok(JavaString(v))
}

/// `checkRInstallation(has_chart_output)`: false when R cannot run (an
/// `htsjdk.samtools.SAMException`); R's own status is ignored, as stock
/// ignores it.
pub fn check_r_installation<T: Transport, S: RService<T>>(
    ch: &mut Channel<T>,
    service: &mut S,
    has_chart_output: bool,
) -> Result<bool, Fault> {
    if has_chart_output {
        let script = "picard/analysis/checkRInstallation.R";
        match r_executor::execute_from_classpath(ch, service, script, &[]) {
            Ok(_) => {}
            Err(Fault::Thrown(t))
                if runtime::token_instanceof(ch, t.id, "htsjdk.samtools.SAMException")? =>
            {
                runtime::token_release(ch, t.id)?;
                return Ok(false);
            }
            Err(f) => return Err(f),
        }
    }
    Ok(true)
}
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
        faq_link()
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
