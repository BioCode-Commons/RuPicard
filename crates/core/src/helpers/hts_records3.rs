//! Glue between the shared sorting collection, mate iterator and BAM writer.
//! The iterator consumes a complete query group. Keep only that group in
//! memory, including when a spilled run ends in the middle of a pair.
use ruhtsjdk::htsjdk::samtools::{BAMRecordCodec, util::SortingCollectionCodec};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, SamPairUtil, SetMateInfoIterator};
use std::io::{self, Read, Write};
use std::sync::Arc;

// Only private mate and duplicate scans can defer tag and sequence
// materialization. Other clients still use the eager decoder.
#[derive(Clone)]
pub(crate) struct MateSpill(BAMRecordCodec<'static>, Option<Arc<SAMFileHeader>>);

impl SortingCollectionCodec<SAMRecord> for MateSpill {
    fn encode(&mut self, rec: &SAMRecord, out: &mut dyn Write) -> io::Result<()> {
        if let Some(header) = &self.1 {
            return BAMRecordCodec::encode_mate_spill(rec, out, header);
        }
        SortingCollectionCodec::encode(&mut self.0, rec, out)
    }

    fn decode(&mut self, input: &mut dyn Read) -> io::Result<Option<SAMRecord>> {
        if let Some(header) = &self.1 {
            return BAMRecordCodec::decode_query_spill(input, header);
        }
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
        Self::for_output(header, io, false)
    }
    pub(crate) fn for_output(
        header: Arc<SAMFileHeader>,
        io: &AlignmentIo,
        packed: bool,
    ) -> NativeResult<Self> {
        Self::configured(header, io, packed, |a, b| {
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
        Self::configured(header, io, false, cmp)
    }
    pub(crate) fn configured(
        header: Arc<SAMFileHeader>,
        io: &AlignmentIo,
        packed: bool,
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
        let codec = MateSpill(
            BAMRecordCodec::new(header.clone()),
            packed.then(|| header.clone()),
        );
        let dir = io.tmp.clone().unwrap_or_else(std::env::temp_dir);
        let mut rows = SortingCollection::newInstanceFromPaths(
            codec,
            compare,
            io.max_records.unwrap_or(500000),
            [dir],
        )?;
        if packed {
            rows.use_query_name_run_order();
            // Keep STRICT validation and comparison failures on this thread.
            if io.policy == "SILENT" {
                rows.prepare_mate_spill_reader(header);
            }
        }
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
        self.consume_sorted(false, process)
    }

    pub(crate) fn consume_for_mate_fix<R>(
        &mut self,
        process: impl FnOnce(&mut RecordStream<'_>) -> NativeResult<R>,
    ) -> NativeResult<R> {
        self.consume_sorted(true, |source| {
            // Picard wraps the sorted input in its own PeekableIterator
            // before SetMateInfoIterator reads from it. Advancing the inner
            // iterator may fail before the caller can use the current row.
            let mut pending = source.next().transpose()?;
            process(&mut std::iter::from_fn(|| {
                let record = pending.take()?;
                match source.next().transpose() {
                    Ok(next) => {
                        pending = next;
                        Some(Ok(record))
                    }
                    Err(error) => Some(Err(error)),
                }
            }))
        })
    }

    // Only opt in for comparators that have Java's query-name semantics.
    pub(crate) fn consume_sorted<R>(
        &mut self,
        check_empty_insertion: bool,
        process: impl FnOnce(&mut RecordStream<'_>) -> NativeResult<R>,
    ) -> NativeResult<R> {
        let mut iter = if check_empty_insertion {
            self.rows.query_name_iterator()?
        } else {
            self.rows.iterator()?
        };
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
    emit: impl FnMut(SAMRecord) -> NativeResult<()>,
) -> NativeResult<i64> {
    fix_mates_for_output(records, cigar, ignore_missing, false, emit)
}

pub(crate) fn fix_mates_for_output(
    records: &mut RecordStream<'_>,
    cigar: bool,
    ignore_missing: bool,
    packed: bool,
    mut emit: impl FnMut(SAMRecord) -> NativeResult<()>,
) -> NativeResult<i64> {
    let mut group: Vec<SAMRecord> = Vec::new();
    let mut mate_tags = Vec::new();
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
        // Exactly one ordinary first and one ordinary second need no second
        // grouping pass or per-pair VecDeque. Preserve the input order even
        // when the second mate comes first. All unusual groups, including
        // missing, duplicate and supplemental reads, use SetMateInfoIterator.
        if packed
            && let [a, b] = group.as_mut_slice()
            && a.getReadName().is_some()
        {
            const MASK: i32 = 0x1 | 0x40 | 0x80 | 0x100 | 0x800;
            let pair = match (a.getFlags() & MASK, b.getFlags() & MASK) {
                (0x41, 0x81) => Some((a, b)),
                (0x81, 0x41) => Some((b, a)),
                _ => None,
            };
            if let Some((first, second)) = pair {
                SamPairUtil::setMateInfoForBamOutputWithBuffer(
                    first,
                    second,
                    cigar,
                    &mut mate_tags,
                )?;
                for rec in group.drain(..) {
                    emit(rec)?;
                }
                if cigar {
                    count = count.wrapping_add(2);
                }
                continue;
            }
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
