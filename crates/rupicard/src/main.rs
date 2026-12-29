//! The `rupicard` command. See [`rupicard::cli`].
#![forbid(unsafe_code)]

fn main() {
    rupicard_core::helpers::open_files::raise_limit();
    std::process::exit(rupicard::cli::dispatch::run_os(std::env::args_os().skip(1)));
}
