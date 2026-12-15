//! Minimal command-line surface of the native binary.

use crate::registry::TOOLS;

/// Runs the native binary and returns the process exit code.
pub fn run(args: impl Iterator<Item = String>) -> i32 {
    let args: Vec<String> = args.collect();
    if args.len() == 1 && args[0] == "--list-tools" {
        for tool in TOOLS {
            println!("{}\t{}", tool.name, tool.route.as_str());
        }
        0
    } else {
        eprintln!("usage: rupicard-native --list-tools");
        2
    }
}
