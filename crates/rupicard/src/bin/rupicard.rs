//! The RuPicard launcher's decision maker, `rupicard-launch` (PLAN-v1 4.2,
//! PLAN-v2 2.4). The launcher's entry point is the stub it writes
//! (`target/release/rupicard`); see `rupicard::stub` and `rupicard::launch`.

fn main() {
    let argv: Vec<std::ffi::OsString> = std::env::args_os().skip(1).collect();
    std::process::exit(rupicard::launch::entry(&argv));
}
