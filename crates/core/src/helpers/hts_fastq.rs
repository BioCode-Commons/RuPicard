//! Shared argument access for commands not yet ported to the native entry point.
use ruhtsjdk::htsjdk::samtools::SAMRecordError;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;

use super::hts_records as hts;
use crate::picard::cmdline::command_line_program::Clp;

pub(crate) fn flag<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
    key: &str,
) -> Result<bool, Fault> {
    match hts::field(clp, class, key)? {
        Value::Bool(v) => Ok(v),
        _ => Err(Fault::Internal(format!("invalid flag {key}"))),
    }
}

pub(crate) fn number<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
    key: &str,
) -> Result<Option<i32>, Fault> {
    match hts::field(clp, class, key)? {
        Value::Null => Ok(None),
        Value::Int(v) => Ok(Some(v)),
        _ => Err(Fault::Internal(format!("invalid integer {key}"))),
    }
}

pub(crate) fn text<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
    key: &str,
) -> Result<Option<String>, Fault> {
    match hts::field(clp, class, key)? {
        Value::Null => Ok(None),
        Value::Str(v) => v
            .to_string_exact()
            .map(Some)
            .ok_or_else(|| Fault::Internal(format!("invalid UTF-16 {key}"))),
        _ => Err(Fault::Internal(format!("invalid string {key}"))),
    }
}

pub(crate) fn record_error<T: Transport>(ch: &mut Channel<T>, e: SAMRecordError) -> Fault {
    hts::exception(ch, e.className(), e.getMessageOrNull().map(str::to_owned))
}
