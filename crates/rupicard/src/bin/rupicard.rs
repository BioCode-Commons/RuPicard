//! The RuPicard launcher (PLAN-v1 4.2, PLAN-v2 2.4). See `rupicard::launch`.

fn main() {
    let argv: Vec<std::ffi::OsString> = std::env::args_os().skip(1).collect();
    let env: Vec<(std::ffi::OsString, std::ffi::OsString)> = std::env::vars_os().collect();
    std::process::exit(rupicard::launch::main(&argv, &env));
}
