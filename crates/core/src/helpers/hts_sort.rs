//! Synchronous BAM output for commands that change the header. Keep the
//! sorting collection separate so progress effects can use the front JVM
//! immediately, including during the final merge. Only the library compares
//! records, encodes spilled runs and merges equal keys.

use crate::helpers::hts_records as hts;
use crate::picard::cmdline::command_line_program::{Clp, CommonArguments};
use ruhtsjdk::htsjdk::samtools::util::{SortingCollection, SortingError};
use ruhtsjdk::htsjdk::samtools::{
    BAMRecordCodec, FactorySAMFileWriter, SAMFileHeader, SAMFileWriterFactory, SAMFileWriterImpl,
    SAMRecord, SAMRecordError, SAMWriterError, SortOrder,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime;
use std::cell::OnceCell;
use std::rc::Rc;
use std::sync::Arc;

pub(crate) fn order<T: Transport>(clp: &mut Clp<'_, T>, class: &str) -> Result<SortOrder, Fault> {
    let Value::Enum { name, .. } = hts::field(clp, class, "SORT_ORDER")? else {
        return Err(Fault::Internal("missing SORT_ORDER".into()));
    };
    SortOrder::valueOf(&name.to_string_lossy()).map_err(Fault::Internal)
}

pub(crate) fn info<T: Transport>(ch: &mut Channel<T>, class: &str, msg: &str) -> Result<(), Fault> {
    runtime::log(
        ch,
        class,
        runtime::Level::Info,
        None,
        &[Value::Str(JavaString::of(msg))],
    )?;
    ch.flush()
}

/// The factory owns the digest and index. Retry only the specific failure
/// from File::create, never a failure initializing a sidecar or header.
pub(crate) fn writer<T: Transport>(
    ch: &mut Channel<T>,
    header: Arc<SAMFileHeader>,
    output: &str,
    opts: &CommonArguments,
) -> Result<FactorySAMFileWriter<'static>, Fault> {
    let result = SAMFileWriterFactory::new()
        .setUseAsyncIo(false)
        .setCreateIndex(opts.create_index)
        .setCreateMd5File(opts.create_md5_file)
        .setCompressionLevel(opts.compression_level)
        .makeBAMWriter(header, true, output);
    if let Err(SAMWriterError::Sorting(SortingError::RuntimeIOException(e))) = &result
        && e.to_string().starts_with("Error opening file: ")
    {
        return Err(hts::open_error(ch, output));
    }
    hts::log_deflater(ch)?;
    result.map_err(|e| hts::write_error(ch, e, output))
}

type Compare = Box<dyn Fn(&SAMRecord, &SAMRecord) -> i32>;

pub(crate) struct Sorter {
    header: Arc<SAMFileHeader>,
    records: SortingCollection<SAMRecord, BAMRecordCodec<'static>, Compare>,
    error: Rc<OnceCell<SAMRecordError>>,
}

impl Sorter {
    pub(crate) fn new<T: Transport>(
        ch: &mut Channel<T>,
        header: Arc<SAMFileHeader>,
        opts: &CommonArguments,
    ) -> Result<Self, Fault> {
        let cmp = header
            .getSortOrder()
            .getComparatorInstance()
            .ok_or_else(|| Fault::Internal("missing sort comparator".into()))?;
        let error = Rc::new(OnceCell::new());
        let failure = error.clone();
        let compare: Compare = Box::new(move |a, b| {
            if failure.get().is_some() {
                return 0;
            }
            cmp.compare(a, b).unwrap_or_else(|e| {
                let _ = failure.set(e);
                0
            })
        });
        // The template has installed the last TMP_DIR as java.io.tmpdir.
        let directory = runtime::property(ch, "java.io.tmpdir")?
            .and_then(|s| s.to_string_exact())
            .ok_or_else(|| Fault::Internal("missing java.io.tmpdir".into()))?;
        let limit = opts
            .max_records_in_ram
            .unwrap_or_else(SAMFileWriterImpl::getDefaultMaxRecordsInRam);
        let records = SortingCollection::newInstanceFromPaths(
            BAMRecordCodec::new(header.clone()),
            compare,
            limit,
            [directory],
        )
        .map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
        Ok(Self {
            header,
            records,
            error,
        })
    }

    pub(crate) fn add(&mut self, mut rec: SAMRecord) -> Result<(), SAMWriterError> {
        rec.setHeaderStrict(Some(self.header.clone()))?;
        let added = self.records.add(rec);
        if let Some(e) = self.error.get() {
            return Err(e.clone().into());
        }
        Ok(added?)
    }

    pub(crate) fn drain<T: Transport>(
        mut self,
        ch: &mut Channel<T>,
        output: &str,
        mut write: impl FnMut(&mut Channel<T>, SAMRecord) -> Result<(), Fault>,
    ) -> Result<(), Fault> {
        let check = |ch: &mut Channel<T>| match self.error.get() {
            Some(e) => Err(hts::write_error(ch, e.clone().into(), output)),
            None => Ok(()),
        };
        let iter = self.records.iterator();
        check(ch)?;
        for rec in iter.map_err(|e| hts::write_error(ch, e.into(), output))? {
            check(ch)?;
            let rec = rec.map_err(|e| hts::write_error(ch, e.into(), output))?;
            write(ch, rec)?;
        }
        self.records.cleanup();
        Ok(())
    }
}
