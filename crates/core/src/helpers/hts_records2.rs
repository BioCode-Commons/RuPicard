//! Shared record errors and block-copy setup for header-changing commands.
use ruhtsjdk::htsjdk::samtools::{SAMException, SAMRecordError, util::BlockCompressedOutputStream};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use std::io;

use super::hts_records as hts;

pub(crate) fn record_error<T: Transport>(ch: &mut Channel<T>, e: SAMRecordError) -> Fault {
    hts::exception(ch, e.className(), e.getMessageOrNull().map(str::to_owned))
}

/// The block-copy APIs take the compression level from the process default.
/// Restore it before translating any exception from the operation.
pub(crate) fn block_copy<T: Transport>(
    ch: &mut Channel<T>,
    level: i32,
    copy: impl FnOnce() -> io::Result<()>,
) -> Result<(), Fault> {
    let old = BlockCompressedOutputStream::getDefaultCompressionLevel();
    BlockCompressedOutputStream::setDefaultCompressionLevel(level).map_err(Fault::Internal)?;
    let result = copy();
    BlockCompressedOutputStream::setDefaultCompressionLevel(old).map_err(Fault::Internal)?;
    result.map_err(|error| {
        if let Some(sam) = error
            .get_ref()
            .and_then(|e| e.downcast_ref::<SAMException>())
        {
            sam_error(ch, sam)
        } else {
            hts::exception(
                ch,
                "htsjdk.samtools.util.RuntimeIOException",
                Some(error.to_string()),
            )
        }
    })
}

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
