//! Port of `picard/sam/SamErrorMetric/CollectSamErrorMetrics.java` (owner: T31).

use super::base_error_aggregation::{Tables, reports};
use crate::helpers::{hts_records as hts, hts_sort::info};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;
use crate::picard::sam::markduplicates::util::{
    abstract_mark_duplicates_command_line_program::caps, optical_duplicate_finder::Progress,
};
use ruhtsjdk::htsjdk::samtools::{
    SamReader, SortOrder,
    reference::{
        ReferenceSequenceFileWalker, SamLocusAndReferenceError, SamLocusAndReferenceIterator,
    },
    util::{LocusIteratorError, SamLocusIterator},
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    bytes,
    runtime::{self, Level},
};

const CLASS: &str = "picard.sam.SamErrorMetric.CollectSamErrorMetrics";
#[derive(Default)]
pub struct CollectSamErrorMetrics;

fn locus_error<T: Transport>(ch: &mut Channel<T>, err: LocusIteratorError) -> Fault {
    hts::exception(ch, err.className(), err.getMessage())
}

fn iter_error<T: Transport>(ch: &mut Channel<T>, err: SamLocusAndReferenceError) -> Fault {
    hts::exception(ch, err.className(), err.getMessage())
}

impl<T: Transport> Program<T> for CollectSamErrorMetrics {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let common = hts::common(clp)?;
        let output = hts::file(clp, CLASS, "OUTPUT")?;
        let reference = clp
            .reference_sequence
            .clone()
            .ok_or_else(|| Fault::Internal("missing reference".into()))?;
        let (
            Value::Str(input),
            Value::Int(mq),
            Value::Int(bq),
            Value::Int(prior),
            Value::Long(max),
            Value::Int(step),
        ) = (
            hts::field(clp, CLASS, "INPUT")?,
            hts::field(clp, CLASS, "MIN_MAPPING_Q")?,
            hts::field(clp, CLASS, "MIN_BASE_Q")?,
            hts::field(clp, CLASS, "PRIOR_Q")?,
            hts::field(clp, CLASS, "MAX_LOCI")?,
            hts::field(clp, CLASS, "PROGRESS_STEP_INTERVAL")?,
        )
        else {
            return Err(Fault::Internal("missing locus arguments".into()));
        };
        let ch = &mut *clp.ch;
        let caps = caps(runtime::memory(ch)?.max)?;
        let start = runtime::now(ch)?.0;
        let mut progress = Progress::new(ch, step.into(), "Processed", "records", true)?;
        let mut tables = Tables::default();
        let mut count = 0i64;
        {
            let mut reader =
                hts::open(ch, &input.to_string_lossy(), &common.validation_stringency)?;
            let mut walker = ReferenceSequenceFileWalker::fromFile(reference.to_string_lossy())
                .map_err(|e| {
                    hts::exception(ch, e.getClassName(), e.getMessage().map(str::to_owned))
                })?;
            let header = reader
                .getFileHeader()
                .ok_or_else(|| Fault::Internal("missing SAM header".into()))?;
            if header.getSortOrder() != SortOrder::coordinate {
                return Err(picard_exception(
                    ch,
                    &JavaString::of("Input BAM must be sorted by coordinate"),
                ));
            }
            let dict = walker
                .getSequenceDictionary()
                .ok_or_else(|| Fault::Internal("missing reference dictionary".into()))?;
            // NEW_THROWABLE cannot construct AssertionError(Object), and its
            // two-argument form requires a live cause. Do not send an invalid
            // constructor request or manufacture another exception.
            dict.assertSameDictionary(header.getSequenceDictionary())
                .map_err(|e| {
                    Fault::Internal(format!("unsupported java.lang.AssertionError: {e}"))
                })?;
            info(ch, CLASS, "Getting SamLocusIterator")?;
            {
                let log = LocusLog::new();
                let cursor = SamLocusIterator::new(&mut reader);
                log.replay(ch)?;
                let mut loci = cursor.map_err(|e| locus_error(ch, e))?;
                loci.setIncludeIndels(true)
                    .and_then(|_| loci.setEmitUncoveredLoci(false))
                    .map_err(|e| locus_error(ch, e))?;
                loci.setMappingQualityScoreCutoff(mq);
                loci.setQualityScoreCutoff(bq)
                    .map_err(|e| locus_error(ch, e))?;
                info(ch, CLASS, "Using 26 aggregators.")?;
                // Stock omits the dot at the check, then includes it in
                // writeMetricsFileForAggregator.
                for (_, suffix) in reports() {
                    bytes::assert_file_is_writable(
                        ch,
                        &JavaString::of(&format!("{output}{suffix}")),
                    )?;
                }
                info(ch, CLASS, "Starting iteration over loci")?;
                let mut it = SamLocusAndReferenceIterator::new(&mut walker, &mut loci)
                    .map_err(|e| iter_error(ch, e))?;
                let first = it.hasNext();
                log.replay(ch)?;
                first.map_err(|e| iter_error(ch, e))?;
                info(ch, CLASS, "Really starting iteration now.")?;
                // With PROBABILITY fixed at one and no VCF every visited
                // locus contributes. There is no observable random draw.
                loop {
                    let next = it.nextLocus();
                    log.replay(ch)?;
                    let Some(item) = next.map_err(|e| iter_error(ch, e))? else {
                        break;
                    };
                    tables.add(ch, &item, mq, bq)?;
                    count += 1;
                    if progress.tick(ch)? {
                        let locus = item.getLocus();
                        progress.report(
                            ch,
                            CLASS,
                            locus.getSequenceName().unwrap_or("null"),
                            locus.getPosition(),
                            None,
                        )?;
                    }
                    if max != 0 && count >= max {
                        runtime::log(
                            ch,
                            CLASS,
                            Level::Warning,
                            None,
                            &[Value::str(
                                "Early stopping due to having processed MAX_LOCI loci.",
                            )],
                        )?;
                        ch.flush()?;
                        break;
                    }
                }
            }
            walker
                .close()
                .map_err(|e| Fault::Internal(format!("reference close: {e}")))?;
            reader.close().map_err(|e| hts::read_error(ch, e))?;
        }
        info(ch, CLASS, "Iteration complete, generating metric files")?;
        tables.write(clp, &caps, &output, prior)?;
        let elapsed = (runtime::now(clp.ch)?.0 - start) / 1000;
        let msg = runtime::format(
            clp.ch,
            "Examined %d loci, Processed %d loci, Skipped %d loci.\nComputation took %d seconds.",
            &[
                Value::Long(count),
                Value::Long(count),
                Value::Long(0),
                Value::Long(elapsed),
            ],
        )?;
        info(clp.ch, CLASS, &msg.to_string_lossy())?;
        Ok(0)
    }
}

// Same warning bridge as the WGS processor, private to its module.
// The iterator itself can warn on construction and at its first capped
// position. Keep the message and let HTSJDK in the JVM timestamp and filter it.
use ruhtsjdk::htsjdk::samtools::util::{Log, LogStream};
use std::{
    io::{self, Write},
    sync::mpsc,
};

struct Warnings(mpsc::Sender<Vec<u8>>);
impl Write for Warnings {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.0
            .send(bytes.to_vec())
            .map_err(|_| io::ErrorKind::BrokenPipe)?;
        Ok(bytes.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

struct LocusLog {
    old: LogStream,
    queue: mpsc::Receiver<Vec<u8>>,
}
impl LocusLog {
    pub fn new() -> Self {
        let old = Log::getGlobalPrintStream();
        let (sender, queue) = mpsc::channel();
        Log::setGlobalPrintStream(LogStream::new(Warnings(sender)));
        Self { old, queue }
    }
    pub fn replay<T: Transport>(&self, ch: &mut Channel<T>) -> Result<(), Fault> {
        for bytes in self.queue.try_iter() {
            let line = String::from_utf8_lossy(&bytes);
            let mut fields = line.trim_end_matches('\n').splitn(4, '\t');
            if let (Some("WARNING"), Some(_), Some("AbstractLocusIterator"), Some(msg)) =
                (fields.next(), fields.next(), fields.next(), fields.next())
            {
                runtime::log(
                    ch,
                    "htsjdk.samtools.util.AbstractLocusIterator",
                    Level::Warning,
                    None,
                    &[Value::str(msg)],
                )?;
            } else {
                return Err(Fault::Internal(format!("unexpected locus log: {line}")));
            }
        }
        Ok(())
    }
}
impl Drop for LocusLog {
    fn drop(&mut self) {
        Log::setGlobalPrintStream(self.old.clone());
    }
}
