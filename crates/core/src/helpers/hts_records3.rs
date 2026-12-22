//! Glue between the shared sorting collection, mate iterator and BAM writer.
//! The iterator consumes a complete query group. Keep only that group in
//! memory, including when a spilled run ends in the middle of a pair.
use ruhtsjdk::htsjdk::samtools::{BAMRecordCodec, util::SortingCollectionCodec};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, SetMateInfoIterator};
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
