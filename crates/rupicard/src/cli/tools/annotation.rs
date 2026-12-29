//! Commands of the Java package `picard.annotation`: from the parsed arguments to the command's Rust type.

use crate::cli::command::{Command, Values, command};
use rupicard_core::picard::cmdline::command_line_program::{CommandLineProgram, NativeResult};

/// Binds the arguments of a command of this package.
pub(in crate::cli) fn bind(tool: &'static str, a: Values) -> NativeResult<Box<dyn Command>> {
    Ok(command(move |state| run(tool, a, state)))
}

/// The commands without their own validation.
fn run(tool: &str, a: Values, state: &CommandLineProgram) -> NativeResult<i32> {
    match tool {
        "SortGff" => {
            use rupicard_core::picard::annotation::sort_gff::SortGff;
            return SortGff::default().doWork(
                a.get("INPUT")?,
                a.get("OUTPUT")?,
                a.nullable("SEQUENCE_DICTIONARY")?,
                a.get("nRecordsInMemory")?,
                state.TMP_DIR.last().cloned().unwrap_or_default(),
                a.get("COMPRESSION_LEVEL")?,
            );
        }
        _ => Err(format!("Unsupported standalone command {tool}").into()),
    }
}
