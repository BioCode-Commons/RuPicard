//! BAM writers for commands that change the header. Delegate record I/O,
//! progress and exception translation to the shared record helpers.
use ruhtsjdk::htsjdk::samtools::{
    FactorySAMFileWriter, SAMException, SAMFileHeader, SAMFileWriterFactory, SAMRecordError,
    util::BlockCompressedOutputStream,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use std::{io, sync::Arc};

use super::hts_records as hts;
use crate::picard::cmdline::command_line_program::CommonArguments;

pub(crate) fn record_error<T: Transport>(ch: &mut Channel<T>, e: SAMRecordError) -> Fault {
    hts::exception(ch, e.className(), e.getMessageOrNull().map(str::to_owned))
}

pub(crate) fn writer<T: Transport>(
    ch: &mut Channel<T>,
    header: Arc<SAMFileHeader>,
    output: &str,
    opts: &CommonArguments,
    presorted: bool,
    first: bool,
) -> Result<FactorySAMFileWriter<'static>, Fault> {
    let mut factory = SAMFileWriterFactory::new();
    factory
        .setCreateIndex(opts.create_index)
        .setCreateMd5File(opts.create_md5_file)
        .setCompressionLevel(opts.compression_level);
    if let Some(limit) = opts.max_records_in_ram {
        factory.setMaxRecordsInRam(limit);
    }
    let writer = factory
        .makeBAMWriter(header, presorted, output)
        .map_err(|e| {
            if e.getMessage()
                .is_some_and(|m| m.starts_with("Error opening file: "))
            {
                hts::open_error(ch, output)
            } else {
                hts::write_error(ch, e, output)
            }
        })?;
    if first {
        hts::log_deflater(ch)?;
    }
    Ok(writer)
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
