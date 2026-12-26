//! Standalone entry point. Only implemented commands may run here.
#![forbid(unsafe_code)]

fn main() {
    std::process::exit(rupicard::cli::run_os(std::env::args_os().skip(1)));
}
