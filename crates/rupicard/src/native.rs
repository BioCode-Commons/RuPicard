//! The native runtime's entry (docs/BOUNDARY.md, "A run"): what the core
//! does between `Boot.main` calling it and `Boot.finish` ending the command.
//!
//! 1. HANDSHAKE, then the platform checks ([`crate::platform`]). A failure
//!    is an internal error: the message on stderr, exit 70, nothing run.
//! 2. The "begin" provenance record.
//! 3. The command: the no-op probe, or the template around a tool body
//!    ([`template`]). No tool body is ported yet: with
//!    `-Drupicard.selftest=true` the tools of [`TEMPLATE_PROBE_TOOLS`] run the
//!    template around [`StockBody`], their own stock body in Java (the S0C
//!    template probe); any other tool is an internal error.
//! 4. The effect log flushed, the Java tally read and compared with the
//!    core's, the "end" record, and the outcome for `Boot.finish`.

use crate::launch::{EXIT_INTERNAL, TableDir, argv_sha256, load_context};
use crate::pins::{self, Pins};
use crate::platform::{self, Expected, Verified};
use crate::provenance::{self, Ending, Phase, Record, Route, ToolId, Trace};
use crate::recheck::Recheck;
use crate::routing::Invocation;
use crate::sha256;
use rupicard_boundary::batch::{self, Caps, Requested};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_core::helpers::h_discover::extract_command_line_program;
use rupicard_core::picard::cmdline::command_line_program::{
    self, Clp, ParseCheck, Phase as TemplatePhase, Program, instance_main,
};
use rupicard_spi::{runtime, selftest};
use std::ffi::OsString;
use std::io::Write;
use std::path::PathBuf;

/// The dependency-free no-op probe (PLAN-v2 M18, decision 16): handshake,
/// checks, provenance, then `System.exit(code)`; it touches no third-party
/// class. Reachable only with `-Drupicard.selftest=true`.
pub const PROBE: &str = "rupicard-noop-probe";

/// The boot jar, relative to the checkout (built by `boot/build_boot.sh`).
pub const BOOT_JAR: &str = "target/boot/rupicard-boot.jar";

/// How `Boot.finish` ends the command.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Outcome {
    /// `System.exit(code)`.
    Exit(i32),
    /// Rethrow the token's Throwable from `Boot.main`.
    Rethrow(i64),
}

impl Outcome {
    /// The long `Boot.finish` takes: `(kind << 56) | value`, kind 0 exit (the
    /// code in 32 bits), 1 rethrow (the token).
    pub fn encode(self) -> i64 {
        match self {
            Outcome::Exit(c) => i64::from(c as u32),
            Outcome::Rethrow(t) => (1i64 << 56) | t,
        }
    }
}

/// What the core needs to know about its installation.
#[derive(Clone, Debug)]
pub struct Setup {
    /// The pins.
    pub pins: Pins,
    /// The boot jar built with this core.
    pub boot_jar: PathBuf,
    /// `gen/registry.tsv`.
    pub registry_tsv: PathBuf,
    /// `gen/modules.tsv`.
    pub modules_tsv: PathBuf,
    /// In process: this core library's file. None with an out-of-process
    /// transport (tests).
    pub core: Option<PathBuf>,
    /// The environment the record and the batch caps are read from.
    pub env: Vec<(OsString, OsString)>,
}

impl Setup {
    /// The installation of this checkout, in process.
    pub fn in_process() -> Result<Setup, String> {
        let root = pins::checkout_root();
        Ok(Setup {
            pins: pins::load(&pins::pins_path())?,
            boot_jar: root.join(BOOT_JAR),
            registry_tsv: root.join("gen/registry.tsv"),
            modules_tsv: root.join("gen/modules.tsv"),
            core: Some(platform::own_file()?),
            env: std::env::vars_os().collect(),
        })
    }

    fn env(&self, name: &str) -> Option<&OsString> {
        self.env
            .iter()
            .rev()
            .find(|(n, _)| n == name)
            .map(|(_, v)| v)
    }
}

fn say(msg: &str) {
    let mut e = std::io::stderr().lock();
    let _ = e.write_all(msg.as_bytes());
    let _ = e.flush();
}

/// The run's state for the record.
struct Run {
    record: Option<Record>,
    out: Option<PathBuf>,
    begin: Option<provenance::Begin>,
}

impl Run {
    fn finish(&mut self, rec: &Record) -> Result<(), String> {
        if let Some(begin) = self.begin.take() {
            begin
                .finish(rec)
                .map_err(|e| format!("cannot finish the provenance record: {e}"))?;
        }
        Ok(())
    }
}

/// The in-process entry ([`crate::jni`]): the installation of this
/// checkout, then [`run`].
pub fn entry<T: Transport>(t: T) -> Outcome {
    match Setup::in_process() {
        Ok(s) => run(t, &s),
        Err(e) => {
            say(&format!("rupicard: internal error: {e}\n"));
            Outcome::Exit(EXIT_INTERNAL)
        }
    }
}

/// Exit status of a usage error (`RUPICARD_BATCH_SIZE`), as the launcher's.
pub const EXIT_USAGE: i32 = crate::launch::EXIT_USAGE;

/// Runs the command over `t` and returns the outcome for `Boot.finish`.
///
/// An invalid `RUPICARD_BATCH_SIZE` ends the command first, before any call
/// into Java and any record: one line on stderr, exit 2.
pub fn run<T: Transport>(t: T, setup: &Setup) -> Outcome {
    let values: Vec<&std::ffi::OsStr> = setup
        .env
        .iter()
        .filter(|(n, _)| n == batch::ENV)
        .map(|(_, v)| v.as_os_str())
        .collect();
    let requested = match batch::requested(&values) {
        Ok(r) => r,
        Err(msg) => {
            say(&format!("{msg}\n"));
            return Outcome::Exit(EXIT_USAGE);
        }
    };
    let mut ch = Channel::new(t);
    let mut run = Run {
        record: None,
        begin: None,
        out: setup.env(provenance::ENV_OUT).map(PathBuf::from),
    };
    match drive(&mut ch, setup, &mut run, requested) {
        Ok(o) => o,
        Err(msg) => {
            say(&format!("rupicard: internal error: {msg}\n"));
            if let Some(mut rec) = run.record.take() {
                rec.phase = Phase::End;
                rec.route = Route::InternalError;
                rec.ending = Some(Ending::Exit(EXIT_INTERNAL));
                rec.tally = ch.tally().clone();
                if let Err(m) = run.finish(&rec) {
                    say(&format!("rupicard: internal error: {m}\n"));
                }
            }
            Outcome::Exit(EXIT_INTERNAL)
        }
    }
}

/// The stock class of a registry entry: `picard.` and its Java path.
pub fn stock_class(java_path: &str) -> String {
    format!(
        "picard.{}",
        java_path.trim_end_matches(".java").replace('/', ".")
    )
}

/// The entry symbol of a Java file: its Rust module path from
/// `gen/modules.tsv` (`crates/core/src/picard/sam/x.rs` becomes
/// `rupicard_core::picard::sam::x`).
pub fn entry_symbol(modules_tsv: &std::path::Path, java_path: &str) -> Result<String, String> {
    let text = std::fs::read_to_string(modules_tsv)
        .map_err(|e| format!("{}: {e}", modules_tsv.display()))?;
    for line in text.lines() {
        let mut f = line.split('\t');
        if f.next() == Some(java_path) {
            let rs = f.nth(1).unwrap_or("");
            let m = rs
                .strip_prefix("crates/core/src/")
                .and_then(|p| p.strip_suffix(".rs"))
                .ok_or_else(|| format!("{}: odd module path {rs:?}", modules_tsv.display()))?;
            return Ok(format!("rupicard_core::{}", m.replace('/', "::")));
        }
    }
    Err(format!("{}: no row for {java_path}", modules_tsv.display()))
}

fn fault(f: Fault) -> String {
    match f {
        Fault::Internal(m) => m,
        Fault::Thrown(t) => format!(
            "unexpected Java exception at the boundary: {}",
            t.describe()
        ),
    }
}

/// The tools the template probe runs: one for `doWork`, one whose
/// `customCommandLineValidation` fails without needing R. The probe's carrier
/// has no default metrics headers, so a tool that writes metrics would not
/// match stock.
pub const TEMPLATE_PROBE_TOOLS: [&str; 2] = ["CalculateReadGroupChecksum", "ViewSam"];

/// The template probe's tool body (self-test only): the stock tool's own
/// `customCommandLineValidation` and `doWork`, run in Java on its carrier.
/// The template keeps the parser and the command line in Rust, so the
/// carrier's private fields get them before its code runs.
pub struct StockBody;

impl<T: Transport> Program<T> for StockBody {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        let parser = clp.command_line_parser()?;
        clp.set_field("commandLineParser", &Value::Handle(parser.0))?;
        let line = clp.command_line().cloned().map_or(Value::Null, Value::Str);
        clp.set_field("commandLine", &line)?;
        let carrier = clp.carrier.0;
        selftest::call_validation(clp.ch, carrier)
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let carrier = clp.carrier.0;
        selftest::call_do_work(clp.ch, carrier)
    }
}

/// The native body of a tool, if this build has one. The package that ports a
/// tool adds its line here; [`drive`] puts the template and the recheck around
/// it.
fn port<T: Transport>(_tool: &str) -> Option<Box<dyn Program<T>>> {
    None
}

/// Runs `new PicardCommandLine().instanceMain(args)` for a known tool around
/// its native `body`: the class scan, the tool object, then the template, with
/// the routing rule's second look at the parsed arguments. Each phase is added
/// to `trace` when it is reached. The second value is what the record says of
/// the outcome.
pub fn template<T: Transport>(
    ch: &mut Channel<T>,
    args: &[JavaString],
    body: &mut dyn Program<T>,
    recheck: &mut Recheck,
    trace: &mut Vec<Trace>,
) -> Result<(Outcome, Ending), String> {
    run_template(ch, args, body, Some(recheck), trace)
}

/// The template around the stock tool's own body: the template probe. No
/// routing rule admits it, so there is nothing to look at twice.
pub fn template_probe<T: Transport>(
    ch: &mut Channel<T>,
    args: &[JavaString],
    trace: &mut Vec<Trace>,
) -> Result<(Outcome, Ending), String> {
    run_template(ch, args, &mut StockBody, None, trace)
}

fn run_template<T: Transport>(
    ch: &mut Channel<T>,
    args: &[JavaString],
    body: &mut dyn Program<T>,
    check: Option<&mut dyn ParseCheck<T>>,
    trace: &mut Vec<Trace>,
) -> Result<(Outcome, Ending), String> {
    let (tool, argv) = args.split_first().ok_or("no tool name")?;
    if !body.reflected_fields().is_empty() {
        runtime::check_fields(ch, body.reflected_fields()).map_err(fault)?;
    }
    trace.push(Trace::Phase("discovery"));
    let mut phase = |p: &TemplatePhase| {
        trace.push(match p {
            TemplatePhase::Parse => Trace::Phase("parse"),
            TemplatePhase::Validation => Trace::Phase("validation"),
            TemplatePhase::Globals => Trace::Phase("globals"),
            TemplatePhase::Banner => Trace::Phase("banner"),
            TemplatePhase::DoWorkEntered => Trace::Phase("dowork-entered"),
            TemplatePhase::DoWorkReturned(c) => Trace::Returned(*c),
            TemplatePhase::DoWorkRaised(c) => Trace::Raised(c.to_string_lossy()),
            TemplatePhase::Finally => Trace::Phase("finally"),
        });
    };
    let r = match extract_command_line_program(ch, tool) {
        Ok(Some((class, carrier))) => {
            instance_main(ch, class, carrier, body, check, argv, &mut phase)
        }
        Ok(None) => {
            return Err(format!(
                "{tool} is not a command of the pinned jar (class scan of {})",
                command_line_program::CLASS
            ));
        }
        Err(f) => {
            phase(&TemplatePhase::Finally);
            Err(f)
        }
    };
    match r {
        Ok(code) => Ok((Outcome::Exit(code), Ending::Exit(code))),
        Err(Fault::Thrown(t)) => Ok((
            Outcome::Rethrow(t.id),
            Ending::Rethrow(t.class().to_string_lossy()),
        )),
        Err(Fault::Internal(m)) => Err(m),
    }
}

fn drive<T: Transport>(
    ch: &mut Channel<T>,
    setup: &Setup,
    run: &mut Run,
    requested: Requested,
) -> Result<Outcome, String> {
    let h = runtime::handshake(ch).map_err(fault)?;
    let expected = Expected {
        pins: setup.pins.clone(),
        boot_jar: setup.boot_jar.clone(),
        core: setup.core.clone(),
    };
    let tool = h
        .args
        .first()
        .map(|a| a.to_string_lossy())
        .unwrap_or_default();
    let args: Vec<OsString> = h
        .args
        .iter()
        .skip(1)
        .map(|a| OsString::from(a.to_string_lossy()))
        .collect();
    let nonce = setup
        .env(provenance::ENV_NONCE)
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let registry_sha256 = sha256::hex_of_file(&setup.registry_tsv)
        .map_err(|e| format!("{}: {e}", setup.registry_tsv.display()))?;
    let verified: Verified = platform::check(&h, &expected).map_err(|errs| errs.join("; "))?;
    if run.out.is_some() && !provenance::valid_nonce(&nonce) {
        return Err(format!(
            "{} is not 32 lowercase hex digits",
            provenance::ENV_NONCE
        ));
    }
    let memory = runtime::memory(ch).map_err(fault)?;
    let caps: Caps = batch::caps(requested, memory.max.max(0) as u64);
    ch.limit_effects(caps.bytes);
    let probe = tool == PROBE;
    let (class, entry) = if probe {
        (
            platform::BOOT_MAIN_CLASS.to_string(),
            "rupicard::native::probe".to_string(),
        )
    } else {
        match crate::registry::TOOLS.iter().find(|t| t.name == tool) {
            Some(t) => (
                stock_class(t.java_path),
                entry_symbol(&setup.modules_tsv, t.java_path)?,
            ),
            None => (String::new(), String::new()),
        }
    };
    // The self-test property never takes a native body past its rule: with it,
    // these tools run stock's own body.
    let probe_template = h.self_test && TEMPLATE_PROBE_TOOLS.contains(&tool.as_str());
    let mut native = match port::<T>(&tool) {
        Some(body) if !probe_template => {
            let registry: Vec<&str> = crate::registry::TOOLS.iter().map(|t| t.name).collect();
            let options: Vec<OsString> = verified
                .input_arguments
                .iter()
                .map(OsString::from)
                .collect();
            let cwd = std::env::current_dir().ok();
            let recheck = Recheck::load(
                h.route.as_deref(),
                &tool,
                &registry,
                &TableDir(pins::routing_dir()),
                &|| {
                    load_context(
                        &crate::argschema::schema_path(),
                        &crate::ioargs::io_args_path(),
                        &crate::approvals::approvals_dir(),
                        &setup.pins.picard_jar_sha256,
                    )
                },
                &Invocation {
                    jvm: &options,
                    args: &args,
                    env: &setup.env,
                    cwd: cwd.as_deref(),
                },
            )?;
            Some((body, recheck))
        }
        _ => None,
    };
    let mut rec = Record {
        nonce,
        phase: Phase::Begin,
        route: Route::Native,
        tool: ToolId {
            name: tool.clone(),
            class,
            entry,
            registry_sha256,
        },
        verified: Some(verified),
        argv_sha256: argv_sha256(&args),
        routing: h
            .route
            .as_deref()
            .and_then(|r| r.rsplit_once(':'))
            .map(|(a, b)| (a.to_string(), b.to_string())),
        trace: vec![Trace::Phase("handshake")],
        ending: None,
        caps,
        tally: ch.tally().clone(),
        java_tally: None,
    };
    if let Some(path) = &run.out {
        match provenance::Begin::publish(path, &rec) {
            Ok(begin) => run.begin = Some(begin),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                say(crate::launch::RECORD_EXISTS);
                return Ok(Outcome::Exit(EXIT_USAGE));
            }
            Err(e) => return Err(format!("cannot write the provenance record: {e}")),
        }
    }
    run.record = Some(rec.clone());

    let mut trace = rec.trace.clone();
    let (outcome, ending) = if probe {
        if !h.self_test {
            return Err(format!("{PROBE} runs only with -Drupicard.selftest=true"));
        }
        let code = match args.first() {
            None => 0,
            Some(a) => a
                .to_str()
                .and_then(|s| s.parse::<i32>().ok())
                .ok_or_else(|| format!("{PROBE}: exit code {a:?} is not an int"))?,
        };
        (Outcome::Exit(code), Ending::Exit(code))
    } else if probe_template || native.is_some() {
        let r = match &mut native {
            Some((body, recheck)) => template(ch, &h.args, &mut **body, recheck, &mut trace),
            None => template_probe(ch, &h.args, &mut trace),
        };
        rec.trace.clone_from(&trace);
        run.record = Some(rec.clone());
        r?
    } else {
        return Err(format!("{tool} has no native implementation in this build"));
    };

    ch.flush().map_err(fault)?;
    let java = runtime::java_tally(ch).map_err(fault)?;
    let mine = ch.tally().clone();
    if java.calls != mine.calls || java.sources != mine.sources {
        return Err(format!(
            "the Java tally differs from the core's: Java {:?} / {:?}, core {:?} / {:?}",
            java.calls, java.sources, mine.calls, mine.sources
        ));
    }
    rec.phase = Phase::End;
    rec.ending = Some(ending);
    rec.tally = mine;
    rec.java_tally = Some(java);
    // Do not retry a failed end publication as an internal-error record.
    run.record = None;
    run.finish(&rec)?;
    Ok(outcome)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn outcome_encoding_matches_boot_finish() {
        assert_eq!(Outcome::Exit(0).encode(), 0);
        assert_eq!(Outcome::Exit(3).encode(), 3);
        assert_eq!(Outcome::Exit(-1).encode(), 0xFFFF_FFFF);
        assert_eq!(Outcome::Rethrow(5).encode(), (1 << 56) | 5);
        assert_eq!(Outcome::Rethrow(1 << 40).encode(), (1 << 56) | (1 << 40));
    }
}
