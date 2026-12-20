//! Standalone entry point. Only implemented commands may run here.
#![forbid(unsafe_code)]

fn main() {
    std::process::exit(rupicard::cli::run(std::env::args().skip(1)));
}
