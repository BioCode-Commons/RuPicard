//! `rupicard-route`: checks routing tables and shows how the launcher's code
//! reads and decides them. It never starts a JVM and never runs a tool.
//!
//! ```text
//! rupicard-route check FILE...              validate routing/<Tool>.toml tables
//! rupicard-route parse FILE                 the TOML subset as JSON (or the error)
//! rupicard-route eval FILE [--min-state S] -- LAUNCHER-ARGV...
//!                                           evaluate one table on an invocation (env from
//!                                           this process); ignores the registry
//! rupicard-route decide DIR -- LAUNCHER-ARGV...
//!                                           the launcher's decision with tables from DIR,
//!                                           the real registry and RUPICARD_BACKEND
//! rupicard-route pins FILE                  validate a pins file and verify its hashes
//! rupicard-route sha256 FILE                sha256 of a file
//! ```
//!
//! Exit status: 0 ok, 1 a check failed or nothing matched, 2 usage.

use std::ffi::OsString;
use std::path::{Path, PathBuf};

use rupicard::launch::{self, TableDir};
use rupicard::registry::TOOLS;
use rupicard::routing::{self, Evaluation, State};
use rupicard::{pins, sha256, toml_subset};

fn usage() -> i32 {
    eprintln!(
        "usage: rupicard-route check FILE... | parse FILE | eval FILE [--min-state S] -- ARGV... | \
         decide DIR -- ARGV... | pins FILE | sha256 FILE"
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

fn run(args: &[OsString]) -> i32 {
    let Some(cmd) = args.first().and_then(|a| a.to_str()) else {
        return usage();
    };
    let rest = &args[1..];
    let names: Vec<&str> = TOOLS.iter().map(|t| t.name).collect();
    match cmd {
        "check" if !rest.is_empty() => {
            let mut bad = 0;
            for f in rest {
                let p = Path::new(f);
                let stem = p
                    .file_stem()
                    .and_then(|s| s.to_str())
                    .unwrap_or_default()
                    .to_string();
                let res = if p.extension().and_then(|e| e.to_str()) != Some("toml") {
                    Err("a routing table is named <Tool>.toml".to_string())
                } else {
                    std::fs::read(p)
                        .map_err(|e| e.to_string())
                        .and_then(|b| routing::parse_table(&b, &stem, &names))
                };
                match res {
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
                                "rule {} state={} verified={} eligible={}",
                                r.id,
                                r.state.as_str(),
                                r.is_verified(),
                                r.is_eligible()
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
        "eval" => {
            let Some((head, argv)) = after_dashdash(rest) else {
                return usage();
            };
            let (file, min) = match head {
                [f] => (f, State::Implemented),
                [f, flag, s] if flag == "--min-state" => match s.to_str() {
                    Some("implemented") => (f, State::Implemented),
                    Some("verified") => (f, State::Verified),
                    Some("eligible") => (f, State::Eligible),
                    _ => return usage(),
                },
                _ => return usage(),
            };
            let p = PathBuf::from(file);
            let stem = p
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or_default()
                .to_string();
            let table = match std::fs::read(&p)
                .map_err(|e| e.to_string())
                .and_then(|b| routing::parse_table(&b, &stem, &names))
            {
                Ok(t) => t,
                Err(e) => {
                    println!("error {}: {e}", p.display());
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
            let env: Vec<(OsString, OsString)> = std::env::vars_os().collect();
            let inv = routing::Invocation {
                jvm: &cl.jvm,
                args: cl.tool_args(),
                env: &env,
            };
            match routing::evaluate(&table, &inv, min) {
                Evaluation::Matched(r) => {
                    println!(
                        "matched {} state={} verified={} eligible={}",
                        r.id,
                        r.state.as_str(),
                        r.is_verified(),
                        r.is_eligible()
                    );
                    0
                }
                Evaluation::NoMatch(why) => {
                    println!("nomatch {why}");
                    1
                }
            }
        }
        "decide" => {
            let Some(([dir], argv)) = after_dashdash(rest) else {
                return usage();
            };
            let env: Vec<(OsString, OsString)> = std::env::vars_os().collect();
            let backend = env
                .iter()
                .rev()
                .find(|(n, _)| n == "RUPICARD_BACKEND")
                .map(|(_, v)| v.as_os_str());
            let mode = match launch::mode(backend) {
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
            let d = launch::decide(mode, &cl, &env, TOOLS, &TableDir(PathBuf::from(dir)));
            print!("{}", launch::explain(mode, &d));
            0
        }
        "pins" if rest.len() == 1 => match pins::load(Path::new(&rest[0])) {
            Err(e) => {
                println!("error {e}");
                1
            }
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
        "sha256" if rest.len() == 1 => match sha256::hex_of_file(Path::new(&rest[0])) {
            Ok(h) => {
                println!("{h}");
                0
            }
            Err(e) => {
                println!("error {e}");
                1
            }
        },
        _ => usage(),
    }
}
