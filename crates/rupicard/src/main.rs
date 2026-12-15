//! Native entry point. The launcher (`bin/rupicard`) decides the route; this
//! binary only lists the generated registry until a command is verified.
#![forbid(unsafe_code)]

fn main() {
    std::process::exit(rupicard::cli::run(std::env::args().skip(1)));
}
