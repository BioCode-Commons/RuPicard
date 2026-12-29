//! Commands of the Java package `picard.reference`: from the parsed arguments to the command's Rust type.

use crate::cli::command::{Command, Values, command};
use rupicard_core::picard::cmdline::command_line_program::{CommandLineProgram, NativeResult};
use rupicard_core::picard::reference::extract_sequences::ExtractSequences;
use rupicard_core::picard::reference::non_n_fasta_size::NonNFastaSize;
use rupicard_core::picard::reference::normalize_fasta::NormalizeFasta;

/// Binds the arguments of a command of this package.
pub(in crate::cli) fn bind(tool: &'static str, a: Values) -> NativeResult<Box<dyn Command>> {
    Ok(command(move |state| run(tool, a, state)))
}

/// The commands without their own validation.
fn run(tool: &str, a: Values, _state: &CommandLineProgram) -> NativeResult<i32> {
    match tool {
        "NormalizeFasta" => NormalizeFasta::doWork(
            a.get("INPUT")?,
            a.get("OUTPUT")?,
            a.get("TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE")?,
            a.get("LINE_LENGTH")?,
        )?,
        "NonNFastaSize" => {
            NonNFastaSize::doWork(a.get("INPUT")?, a.get("OUTPUT")?, a.nullable("INTERVALS")?)?
        }
        "ExtractSequences" => ExtractSequences::doWork(
            a.get("INTERVAL_LIST")?,
            a.get("OUTPUT")?,
            a.get("REFERENCE_SEQUENCE")?,
            a.get("LINE_LENGTH")?,
        )?,
        _ => return Err(format!("Unsupported standalone command {tool}").into()),
    }
    Ok(0)
}
