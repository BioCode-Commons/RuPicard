//! Common flags and SAM exception conversion.
use ruhtsjdk::htsjdk::samtools::SAMException;
use rupicard_boundary::channel::{Channel, Fault, Transport};

use super::hts_records as hts;

pub(crate) fn flag<T: Transport>(
    clp: &mut crate::picard::cmdline::command_line_program::Clp<'_, T>,
    class: &str,
    name: &str,
) -> Result<bool, Fault> {
    match hts::field(clp, class, name)? {
        rupicard_boundary::value::Value::Bool(v) => Ok(v),
        _ => Err(Fault::Internal(format!("expected boolean {name}"))),
    }
}

pub(crate) fn sam_error<T: Transport>(ch: &mut Channel<T>, error: &SAMException) -> Fault {
    hts::exception(
        ch,
        error.getClassName(),
        error.getMessage().map(str::to_owned),
    )
}
