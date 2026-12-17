//! `rupicard-route`: checks routing tables and shows how the launcher's code
//! reads and decides them. It never starts a JVM and never runs a tool.
//!
//! ```text
//! rupicard-route check [CTX] FILE...         validate routing/<Tool>.toml tables, with
//!                                            their state claims
//! rupicard-route parse FILE                  the TOML subset as JSON (or the error)
//! rupicard-route envelope [CTX] FILE RULE    a rule's envelope sha256 (what an approval
//!                                            record names) and its canonical text
//! rupicard-route eval [CTX] FILE [--min-state S] -- LAUNCHER-ARGV...
//!                                            evaluate one table on an invocation (env and
//!                                            cwd from this process), then its preflight
//!                                            (reads files, starts nothing); ignores the registry
//!                                            route; the invocation's tool must be the table's
//! rupicard-route decide [CTX] DIR -- LAUNCHER-ARGV...
//!                                            the launcher's decision with tables from DIR,
//!                                            the real registry and RUPICARD_BACKEND
//! rupicard-route pins FILE                   validate a pins file and verify its hashes
//! rupicard-route approvals DIR               validate DIR/verified.toml and DIR/eligible.toml
//! rupicard-route schema FILE                 validate an argument schema file
//! rupicard-route io [CTX] FILE               validate a table of input and output arguments
//! rupicard-route sha256 FILE                 sha256 of a file
//!
//! CTX: [--schema FILE] [--io FILE] [--approvals DIR], by default the checkout's
//! layout/args-schema.tsv, layout/io-args.tsv and layout/ (verified.toml,
//! eligible.toml).
//! ```
//!
//! Exit status: 0 ok, 1 a check failed or nothing matched, 2 usage.
#![forbid(unsafe_code)]

use std::ffi::OsString;
use std::path::{Path, PathBuf};

use rupicard::approvals::{self, Approvals};
use rupicard::argschema::{self, ArgSchema};
use rupicard::ioargs::{self, IoArgs};
use rupicard::launch::{self, Loaded, TableDir};
use rupicard::preflight;
use rupicard::registry::TOOLS;
use rupicard::routing::{self, Evaluation, State};
use rupicard::{pins, sha256, toml_subset};

fn usage() -> i32 {
    eprintln!(
        "usage: rupicard-route check [CTX] FILE... | parse FILE | envelope [CTX] FILE RULE | \
         eval [CTX] FILE [--min-state S] -- ARGV... | decide [CTX] DIR -- ARGV... | pins FILE | \
         approvals DIR | schema FILE | io [CTX] FILE | sha256 FILE   \
         (CTX: [--schema FILE] [--io FILE] [--approvals DIR])"
    );
    2
}

fn main() {
    let args: Vec<OsString> = std::env::args_os().skip(1).collect();
    std::process::exit(run(&args));
}

fn after_dashdash(args: &[OsString]) -> Option<(&[OsString], &[OsString])> {
    let i = args.iter().position(|a| a == "--")?;
    Some((&args[..i], &args[i + 1..]))
}

/// Options: (--schema, --io, --approvals, --min-state), and the other words.
struct Opts {
    schema: PathBuf,
    io: PathBuf,
    approvals: PathBuf,
    min: State,
    rest: Vec<OsString>,
}

fn opts(args: &[OsString]) -> Option<Opts> {
    let mut o = Opts {
        schema: argschema::schema_path(),
        io: ioargs::io_args_path(),
        approvals: approvals::approvals_dir(),
        min: State::Implemented,
        rest: Vec::new(),
    };
    let mut i = 0;
    while i < args.len() {
        match args[i].to_str() {
            Some("--schema") => o.schema = PathBuf::from(args.get(i + 1)?),
            Some("--io") => o.io = PathBuf::from(args.get(i + 1)?),
            Some("--approvals") => o.approvals = PathBuf::from(args.get(i + 1)?),
            Some("--min-state") => {
                o.min = match args.get(i + 1)?.to_str()? {
                    "implemented" => State::Implemented,
                    "verified" => State::Verified,
                    "eligible" => State::Eligible,
                    _ => return None,
                }
            }
            _ => {
                o.rest.push(args[i].clone());
                i += 1;
                continue;
            }
        }
        i += 2;
    }
    Some(o)
}

fn context(o: &Opts) -> Result<Loaded, String> {
    let p = pins::load(&pins::pins_path())?;
    launch::load_context(&o.schema, &o.io, &o.approvals, &p.picard_jar_sha256)
}

fn stem(p: &Path) -> String {
    p.file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or_default()
        .to_string()
}

fn read_table(
    p: &Path,
    names: &[&str],
    ctx: &Loaded,
    claims: bool,
) -> Result<routing::Table, String> {
    if p.extension().and_then(|e| e.to_str()) != Some("toml") {
        return Err("a routing table is named <Tool>.toml".to_string());
    }
    let b = std::fs::read(p).map_err(|e| e.to_string())?;
    let c = routing::Context {
        registry: names,
        schema: &ctx.schema,
        io: &ctx.io,
        approvals: &ctx.approvals,
    };
    if claims {
        routing::parse_table(&b, &stem(p), &c)
    } else {
        routing::parse_envelopes(&b, &stem(p), &c)
    }
}

fn run(args: &[OsString]) -> i32 {
    let Some(cmd) = args.first().and_then(|a| a.to_str()) else {
        return usage();
    };
    let rest = &args[1..];
    let names: Vec<&str> = TOOLS.iter().map(|t| t.name).collect();
    let fail = |e: String| {
        println!("error {e}");
        1
    };
    match cmd {
        "check" => {
            let Some(o) = opts(rest) else { return usage() };
            if o.rest.is_empty() {
                return usage();
            }
            let ctx = match context(&o) {
                Ok(c) => c,
                Err(e) => return fail(e),
            };
            let mut bad = 0;
            for f in &o.rest {
                let p = Path::new(f);
                match read_table(p, &names, &ctx, true) {
                    Ok(t) => {
                        println!(
                            "ok {} tool={} rules={} sha256={}",
                            p.display(),
                            t.tool,
                            t.rules.len(),
                            t.sha256
                        );
                        for r in &t.rules {
                            println!(
                                "rule {} state={} verified={} eligible={} envelope={}",
                                r.id,
                                r.state.as_str(),
                                r.is_verified(),
                                r.is_eligible(),
                                r.envelope_sha256
                            );
                        }
                    }
                    Err(e) => {
                        bad += 1;
                        println!("error {}: {e}", p.display());
                    }
                }
            }
            i32::from(bad > 0)
        }
        "parse" if rest.len() == 1 => match std::fs::read(&rest[0]) {
            Err(e) => {
                println!("error: {e}");
                1
            }
            Ok(b) => match toml_subset::parse(&b) {
                Ok(t) => {
                    let mut s = String::new();
                    toml_subset::table_to_json(&t, &mut s);
                    println!("{s}");
                    0
                }
                Err(e) => {
                    println!("error: {e}");
                    1
                }
            },
        },
        "envelope" => {
            let Some(o) = opts(rest) else { return usage() };
            let [file, rule] = o.rest.as_slice() else {
                return usage();
            };
            let ctx = match context(&o) {
                Ok(c) => c,
                Err(e) => return fail(e),
            };
            let p = Path::new(file);
            let t = match read_table(p, &names, &ctx, false) {
                Ok(t) => t,
                Err(e) => return fail(format!("{}: {e}", p.display())),
            };
            let rule = rule.to_string_lossy();
            match (
                routing::envelope_sha256(&t, &rule, &ctx.schema, &ctx.io),
                routing::envelope_of(&t, &rule, &ctx.schema, &ctx.io),
            ) {
                (Some(h), Some(e)) => {
                    println!("{h}\n{e}");
                    0
                }
                _ => fail(format!("{}: no rule {rule:?}", p.display())),
            }
        }
        "eval" => {
            let Some((head, argv)) = after_dashdash(rest) else {
                return usage();
            };
            let Some(o) = opts(head) else { return usage() };
            let [file] = o.rest.as_slice() else {
                return usage();
            };
            let ctx = match context(&o) {
                Ok(c) => c,
                Err(e) => return fail(e),
            };
            let p = PathBuf::from(file);
            let table = match read_table(&p, &names, &ctx, true) {
                Ok(t) => t,
                Err(e) => return fail(format!("{}: {e}", p.display())),
            };
            let cl = match launch::split(argv) {
                Ok(c) => c,
                Err(e) => {
                    print!("usage-error {e}");
                    return 1;
                }
            };
            if cl.tool().and_then(|t| t.to_str()) != Some(table.tool.as_str()) {
                println!(
                    "nomatch the invocation's tool {:?} is not the table's tool {}",
                    cl.tool().map(|t| t.to_string_lossy()).unwrap_or_default(),
                    table.tool
                );
                return 1;
            }
            let env = launch::env_pairs(&launch::process_env());
            let cwd = std::env::current_dir().ok();
            let inv = routing::Invocation {
                jvm: &cl.jvm,
                args: cl.tool_args(),
                env: &env,
                cwd: cwd.as_deref(),
            };
            match preflight::admit(&table, &inv, o.min) {
                Ok(Evaluation::Matched(r, _)) => {
                    println!(
                        "matched {} state={} verified={} eligible={}",
                        r.id,
                        r.state.as_str(),
                        r.is_verified(),
                        r.is_eligible()
                    );
                    0
                }
                Err(reason) => {
                    println!("usage-error RUPICARD_PROVENANCE_OUT {reason}");
                    2
                }
                Ok(Evaluation::NoMatch(why)) => {
                    println!("nomatch {why}");
                    1
                }
            }
        }
        "decide" => {
            let Some((head, argv)) = after_dashdash(rest) else {
                return usage();
            };
            let Some(o) = opts(head) else { return usage() };
            let [dir] = o.rest.as_slice() else {
                return usage();
            };
            let env = launch::env_pairs(&launch::process_env());
            let mode = match launch::backend_value(&env).and_then(launch::mode) {
                Ok(m) => m,
                Err(e) => {
                    print!("usage-error {e}");
                    return 1;
                }
            };
            let cl = match launch::split(argv) {
                Ok(c) => c,
                Err(e) => {
                    print!("usage-error {e}");
                    return 1;
                }
            };
            let cwd = std::env::current_dir().ok();
            let load = || context(&o);
            let d = launch::decide(
                mode,
                &cl,
                &env,
                cwd.as_deref(),
                TOOLS,
                &TableDir(PathBuf::from(dir)),
                &load,
            );
            print!("{}", launch::explain(mode, &d));
            0
        }
        "pins" if rest.len() == 1 => match pins::load(Path::new(&rest[0])) {
            Err(e) => fail(e),
            Ok(p) => match p.verify() {
                Ok(()) => {
                    println!("ok");
                    0
                }
                Err(errs) => {
                    for e in errs {
                        println!("mismatch {e}");
                    }
                    1
                }
            },
        },
        "approvals" if rest.len() == 1 => match Approvals::load_dir(Path::new(&rest[0])) {
            Ok(a) => {
                println!(
                    "ok verified={} eligible={}",
                    a.verified.len(),
                    a.eligible.len()
                );
                0
            }
            Err(e) => fail(e),
        },
        "schema" if rest.len() == 1 => match ArgSchema::load(Path::new(&rest[0])) {
            Ok(s) => {
                let mut tools: Vec<&str> = s.args.iter().map(|a| a.tool.as_str()).collect();
                tools.dedup();
                println!(
                    "ok tools={} args={} picard_jar_sha256={}",
                    tools.len(),
                    s.args.len(),
                    s.picard_jar_sha256
                );
                0
            }
            Err(e) => fail(e),
        },
        "io" => {
            let Some(o) = opts(rest) else { return usage() };
            let [file] = o.rest.as_slice() else {
                return usage();
            };
            let t = ArgSchema::load(&o.schema).and_then(|s| IoArgs::load(Path::new(file), &s));
            match t {
                Ok(t) => {
                    let (tools, args) = t.len();
                    println!("ok tools={tools} args={args}");
                    0
                }
                Err(e) => fail(e),
            }
        }
        "sha256" if rest.len() == 1 => match sha256::hex_of_file(Path::new(&rest[0])) {
            Ok(h) => {
                println!("{h}");
                0
            }
            Err(e) => fail(e.to_string()),
        },
        _ => usage(),
    }
}
