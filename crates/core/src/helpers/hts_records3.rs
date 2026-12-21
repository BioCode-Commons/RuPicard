//! Glue between the shared sorting collection, mate iterator and BAM writer.
//! The iterator consumes a complete query group. Keep only that group in
//! memory, including when a spilled run ends in the middle of a pair.
use super::{hts_records as hts, hts_sort::Sorter};
use crate::picard::cmdline::command_line_program::Clp;
use crate::picard::cmdline::command_line_program::CommonArguments;
use ruhtsjdk::htsjdk::samtools::{
    BAMRecordCodec, PgIdGenerator, SAMProgramRecord, util::SortingCollectionCodec,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, SetMateInfoIterator, SortOrder};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime;
use std::io::{self, Read, Write};
use std::sync::Arc;

// SetMateInfoIterator rewrites MQ and MC immediately after the
// query-name merge. Decode all tags once here. A projected tag list
// would be thrown away on the first edit of almost every record.
#[derive(Clone)]
pub(crate) struct MateSpill(BAMRecordCodec<'static>);

impl SortingCollectionCodec<SAMRecord> for MateSpill {
    fn encode(&mut self, rec: &SAMRecord, out: &mut dyn Write) -> io::Result<()> {
        SortingCollectionCodec::encode(&mut self.0, rec, out)
    }

    fn decode(&mut self, input: &mut dyn Read) -> io::Result<Option<SAMRecord>> {
        self.0
            .decodeFrom(input)
            .and_then(|v| v.map(|r| r.intoSAMRecord()).transpose())
            .map_err(io::Error::other)
    }
}

use crate::helpers::hts_records::AlignmentIo;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{
    SAMRecordComparator, SAMRecordQueryNameComparator, util::SortingCollection,
};
use std::{cell::OnceCell, rc::Rc};

type QueryCompare = Box<dyn Fn(&SAMRecord, &SAMRecord) -> i32>;
pub(crate) type RecordStream<'a> = dyn Iterator<Item = NativeResult<SAMRecord>> + 'a;

/// Propagate comparator failures even though the collection accepts an infallible comparator.
pub(crate) struct QuerySorter {
    rows: SortingCollection<SAMRecord, MateSpill, QueryCompare>,
    fault: Rc<OnceCell<String>>,
}
impl QuerySorter {
    pub(crate) fn new(header: Arc<SAMFileHeader>, io: &AlignmentIo) -> NativeResult<Self> {
        Self::with_comparator(header, io, |a, b| {
            SAMRecordQueryNameComparator::new()
                .compare(a, b)
                .map_err(|e| e.to_string())
        })
    }
    pub(crate) fn with_comparator(
        header: Arc<SAMFileHeader>,
        io: &AlignmentIo,
        cmp: impl Fn(&SAMRecord, &SAMRecord) -> Result<i32, String> + 'static,
    ) -> NativeResult<Self> {
        let fault = Rc::new(OnceCell::<String>::new());
        let error = fault.clone();
        let compare: QueryCompare = Box::new(move |a, b| {
            cmp(a, b).unwrap_or_else(|e| {
                let _ = error.set(e);
                0
            })
        });
        let codec = MateSpill(BAMRecordCodec::new(header));
        let dir = io.tmp.clone().unwrap_or_else(std::env::temp_dir);
        let rows = SortingCollection::newInstanceFromPaths(
            codec,
            compare,
            io.max_records.unwrap_or(500000),
            [dir],
        )?;
        Ok(Self { rows, fault })
    }
    pub(crate) fn add(&mut self, rec: SAMRecord) -> NativeResult<()> {
        self.rows.add(rec)?;
        if let Some(e) = self.fault.get() {
            return Err(e.clone().into());
        }
        Ok(())
    }
    pub(crate) fn consume<R>(
        &mut self,
        process: impl FnOnce(&mut RecordStream<'_>) -> NativeResult<R>,
    ) -> NativeResult<R> {
        let mut iter = self.rows.iterator()?;
        if let Some(e) = self.fault.get() {
            return Err(e.clone().into());
        }
        let result = process(&mut iter.by_ref().map(|r| {
            if let Some(e) = self.fault.get() {
                return Err(e.clone().into());
            }
            Ok(r?)
        }));
        iter.close();
        result
    }
    pub(crate) fn cleanup(&mut self) {
        self.rows.cleanup();
    }
}
impl Drop for QuerySorter {
    fn drop(&mut self) {
        self.cleanup();
    }
}

/// Resolve a full query group before emitting any of it. Preserve read and
/// spill errors instead of treating them as end of input.
pub(crate) fn fix_mates(
    records: &mut RecordStream<'_>,
    cigar: bool,
    ignore_missing: bool,
    mut emit: impl FnMut(SAMRecord) -> NativeResult<()>,
) -> NativeResult<i64> {
    let mut group: Vec<SAMRecord> = Vec::new();
    let mut count = 0i64;
    let mut next = records.next().transpose()?;
    while let Some(first) = next.take() {
        group.push(first);
        for item in &mut *records {
            let read = item?;
            if read.getReadName() != group[0].getReadName() {
                next = Some(read);
                break;
            }
            group.push(read);
        }
        let mut pairs = SetMateInfoIterator::withOptions(group.drain(..), cigar, ignore_missing);
        for item in pairs.by_ref() {
            emit(item?)?;
        }
        pairs.close();
        count = count.wrapping_add(pairs.getNumMateCigarsAdded());
    }
    Ok(count)
}

/// HTSJDK buffers addAlignment when the incoming order differs. Apply
/// progress at add time, even when the actual writes happen at close.
pub(crate) fn output_sorter<T: Transport>(
    ch: &mut Channel<T>,
    header: Arc<SAMFileHeader>,
    opts: &CommonArguments,
    presorted: bool,
) -> Result<Option<Sorter>, Fault> {
    if presorted
        || matches!(
            header.getSortOrder(),
            SortOrder::unsorted | SortOrder::unknown
        )
    {
        return Ok(None);
    }
    Sorter::new(ch, header, opts).map(Some)
}

pub(crate) fn add<T: Transport>(
    ch: &mut Channel<T>,
    writer: &mut hts::Writer,
    output: &str,
    sorter: &mut Option<Sorter>,
    mut rec: SAMRecord,
) -> Result<(), Fault> {
    match sorter {
        Some(s) => s.add(rec).map_err(|e| hts::write_error(ch, e, output)),
        None => writer.add(ch, &mut rec, output),
    }
}

pub(crate) fn drain<T: Transport>(
    ch: &mut Channel<T>,
    writer: &mut hts::Writer,
    output: &str,
    sorter: Option<Sorter>,
) -> Result<(), Fault> {
    if let Some(s) = sorter {
        writer.set_sort_order_checking(ch, false, output)?;
        s.drain(ch, output, |ch, r| writer.add_owned(ch, r, output))?;
    }
    Ok(())
}

/// CommandLineProgram.getPGRecord, including the field insertion order.
pub(crate) fn program<T: Transport>(
    clp: &mut Clp<'_, T>,
    header: &SAMFileHeader,
    name: &str,
) -> Result<SAMProgramRecord, Fault> {
    let mut pg = SAMProgramRecord::new(PgIdGenerator::new(header).getNonCollidingId(name));
    pg.setProgramName(Some(name));
    pg.setCommandLine(
        clp.command_line()
            .map(JavaString::to_string_lossy)
            .as_deref(),
    );
    pg.setProgramVersion(clp.version()?.map(|v| v.to_string_lossy()).as_deref());
    Ok(pg)
}

// The downsamplers have a ten-million record reporting interval. Adapt
// SortSam's progress counter with "records" as the unit for both passes.
const FREQUENCY: i64 = 10_000_000;
pub(crate) struct Progress {
    verb: &'static str,
    class: &'static str,
    start: i64,
    last: Option<i64>,
    count: i64,
    backwards: i64,
    chrom: String,
    pos: i32,
    name: Option<String>,
}

impl Progress {
    pub(crate) fn new<T: Transport>(
        ch: &mut Channel<T>,
        class: &'static str,
        verb: &'static str,
    ) -> Result<Self, Fault> {
        Ok(Self {
            verb,
            class,
            start: runtime::now(ch)?.0,
            last: None,
            count: 0,
            backwards: 0,
            chrom: String::new(),
            pos: 0,
            name: None,
        })
    }

    pub(crate) fn sync_before_record<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        writer: &mut hts::Writer,
        output: &str,
    ) -> Result<(), Fault> {
        if self.last.is_none() || self.count % FREQUENCY == FREQUENCY - 1 {
            writer.sync(ch, output)?;
        }
        Ok(())
    }

    pub(crate) fn record<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        rec: &SAMRecord,
    ) -> Result<(), Fault> {
        let chrom = rec.getReferenceName();
        let pos = rec.getAlignmentStart();
        if chrom != self.chrom {
            self.chrom.clear();
            self.chrom.push_str(chrom);
        } else if chrom != "*" && pos < self.pos {
            self.backwards += 1;
        }
        self.pos = pos;
        self.count = self.count.wrapping_add(1);
        if self.count % FREQUENCY == 0 && self.backwards > 1000 {
            self.name = rec.getReadName().map(str::to_owned);
        }
        self.report(ch)
    }

    fn report<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<(), Fault> {
        if self.last.is_none() {
            self.last = Some(runtime::now(ch)?.0);
        }
        if self.count % FREQUENCY != 0 {
            return Ok(());
        }
        let now = runtime::now(ch)?.0;
        let period = (now - self.last.replace(now).unwrap_or(now)) / 1000;
        let sec = (now - self.start) / 1000;
        let elapsed = runtime::format(
            ch,
            "%02d:%02d:%02d",
            &[
                Value::Long(sec / 3600),
                Value::Long(sec / 60 % 60),
                Value::Long(sec % 60),
            ],
        )?;
        let mut number = |v: i64| runtime::decimal_format(ch, "#,###", v as f64);
        let mut location = if self.chrom == "*" {
            "*/*".to_owned()
        } else {
            format!("{}:{}", self.chrom, number(self.pos.into())?)
        };
        if let Some(name) = &self.name {
            location.push_str(".  Last read name: ");
            location.push_str(name);
        }
        let msg = format!(
            "{} {:>13} records.  Elapsed time: {elapsed}s.  Time for last {}: {:>4}s.  Last read position: {location}",
            self.verb,
            number(self.count)?.to_string_lossy(),
            number(FREQUENCY)?,
            number(period)?.to_string_lossy()
        );
        super::hts_sort::info(ch, self.class, &msg)
    }
}
