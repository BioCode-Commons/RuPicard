//! Glue between the shared sorting collection, mate iterator and BAM writer.
//! The iterator consumes a complete query group. Keep only that group in
//! memory, including when a spilled run ends in the middle of a pair.
use ruhtsjdk::htsjdk::samtools::{BAMRecordCodec, util::SortingCollectionCodec};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, SamPairUtil, SetMateInfoIterator};
use std::io::{self, Read, Write};
use std::sync::Arc;

// Equivalence: EQP-MATE-PAIRS
#[derive(Clone)]
pub(crate) struct MateSpill {
    codec: BAMRecordCodec<'static>,
    packed: Option<Arc<SAMFileHeader>>,
    /// The packed encoder has warned about a reference that is too long.
    warned: bool,
}

impl SortingCollectionCodec<SAMRecord> for MateSpill {
    fn encode(&mut self, rec: &SAMRecord, out: &mut dyn Write) -> io::Result<()> {
        if self.packed.is_some() {
            return BAMRecordCodec::encode_mate_spill(rec, out, &mut self.warned);
        }
        SortingCollectionCodec::encode(&mut self.codec, rec, out)
    }

    fn decode(&mut self, input: &mut dyn Read) -> io::Result<Option<SAMRecord>> {
        if let Some(header) = &self.packed {
            return BAMRecordCodec::decode_spill(input, header);
        }
        SortingCollectionCodec::decode(&mut self.codec, input)
    }
}

use crate::helpers::{exceptions, hts_records::AlignmentIo};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{
    SAMRecordComparator, SAMRecordError, SAMRecordQueryNameComparator, SAMWriterError,
    util::{SortingCollection, SortingError},
};
use std::sync::OnceLock;

type QueryCompare = Box<dyn Fn(&SAMRecord, &SAMRecord) -> i32 + Send + Sync>;
pub(crate) type RecordStream<'a> = dyn Iterator<Item = NativeResult<SAMRecord>> + 'a;

/// Propagate comparator failures even though the collection accepts an infallible comparator.
/// Such a failure comes before an error that the sort makes of the answers of the comparator.
pub(crate) struct QuerySorter {
    rows: SortingCollection<SAMRecord, MateSpill, QueryCompare>,
    fault: Arc<OnceLock<SAMRecordError>>,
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
        Self::configured(header, io, packed, true, |a, b| {
            SAMRecordQueryNameComparator::new().compare(a, b)
        })
    }
    /// `names`: the comparator is that of read names, with another text for its errors. Otherwise it
    /// is that of coordinates.
    pub(crate) fn with_comparator(
        header: Arc<SAMFileHeader>,
        io: &AlignmentIo,
        names: bool,
        cmp: impl Fn(&SAMRecord, &SAMRecord) -> Result<i32, SAMRecordError> + Send + Sync + 'static,
    ) -> NativeResult<Self> {
        Self::configured(header, io, false, names, cmp)
    }
    // Equivalence: EQP-SORT-USERS
    fn configured(
        header: Arc<SAMFileHeader>,
        io: &AlignmentIo,
        packed: bool,
        names: bool,
        cmp: impl Fn(&SAMRecord, &SAMRecord) -> Result<i32, SAMRecordError> + Send + Sync + 'static,
    ) -> NativeResult<Self> {
        // Picard unboxes the option here, so a command that needs no sort takes a null.
        let max_records = io.max_records.ok_or_else(|| exceptions::null(r#"Cannot invoke "java.lang.Integer.intValue()" because "this.MAX_RECORDS_IN_RAM" is null"#))?;
        let fault = Arc::new(OnceLock::<SAMRecordError>::new());
        let error = fault.clone();
        let compare: QueryCompare = Box::new(move |a, b| {
            cmp(a, b).unwrap_or_else(|e| {
                let _ = error.set(e);
                0
            })
        });
        let codec = MateSpill {
            codec: BAMRecordCodec::new(header.clone()),
            packed: packed.then_some(header),
            warned: false,
        };
        let dir = io.tmp.clone().unwrap_or_else(std::env::temp_dir);
        let mut rows = SortingCollection::newInstanceFromPaths(codec, compare, max_records, [dir])?;
        if names {
            rows.use_query_name_run_order();
        } else {
            // The difference of two starts overflows only if one is negative.
            rows = rows.withJava17RunSortIf(|r| r.getAlignmentStart() < 0);
        }
        rows.encode_in_pool(BAMRecordCodec::encode_ahead);
        Ok(Self { rows, fault })
    }
    pub(crate) fn add(&mut self, rec: SAMRecord) -> NativeResult<()> {
        let added = self.rows.add(rec);
        if let Some(e) = self.fault.get() {
            return Err(e.clone().into());
        }
        added.map_err(restored)
    }
    pub(crate) fn consume<R>(
        &mut self,
        process: impl FnOnce(&mut RecordStream<'_>) -> NativeResult<R>,
    ) -> NativeResult<R> {
        let iter = self.rows.iterator();
        if let Some(e) = self.fault.get() {
            return Err(e.clone().into());
        }
        let mut iter = iter.map_err(restored)?;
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
/// An error of a record that is written to a run keeps its class.
fn restored(error: SortingError) -> Box<dyn std::error::Error> {
    match SAMWriterError::from(error) {
        SAMWriterError::Sorting(error) => error.into(),
        error => error.into(),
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

// Equivalence: EQP-MATE-PAIRS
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
            if read.tryGetReadName()? != group[0].tryGetReadName()? {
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
            && a.tryGetReadName()?.is_some()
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

#[cfg(test)]
#[test]
fn ordinary_pairs_get_the_mate_information_of_the_iterator() -> NativeResult<()> {
    use ruhtsjdk::htsjdk::samtools::{SAMSequenceRecord, SAMTag, SAMTagValue};
    let mut header = SAMFileHeader::new();
    header.addSequence(SAMSequenceRecord::new("t", 1000)?)?;
    header.addSequence(SAMSequenceRecord::new("u", 1000)?)?;
    let header = Arc::new(header);
    // Flags of the records of one name: ordinary pairs in both orders and on both strands, unmapped
    // reads, and groups that the shortcut has to leave to the iterator.
    let groups: [&[i32]; 14] = [
        &[0x41, 0x81],
        &[0x81, 0x41],
        &[0x51, 0x81],
        &[0x41, 0x91],
        &[0x45, 0x81],
        &[0x41, 0x85],
        &[0x45, 0x85],
        &[0x41, 0x41],
        &[0x41],
        &[0, 0],
        &[0x41, 0x81, 0x841],
        &[0x41, 0x941, 0x81],
        &[0x41, 0x181],
        &[0xc1, 0x81],
    ];
    let mut encoded = Vec::new();
    for round in 0..8usize {
        for (n, flags) in groups.iter().enumerate() {
            let mut group = Vec::new();
            for (i, &flags) in flags.iter().enumerate() {
                let mut rec = SAMRecord::new(header.clone());
                rec.setReadName(format!("q{round}:{n}").as_str());
                rec.setFlags(flags);
                rec.setReferenceIndex((i as i32 * round as i32) % 2)?;
                rec.setAlignmentStart(1 + 40 * i as i32 + round as i32);
                rec.setReadString("ACGTACGTAC");
                rec.setBaseQualities(vec![30; 10]);
                if flags & 4 == 0 {
                    rec.setCigarString(["10M", "3S7M", "4M2D6M"][(i + round) % 3]);
                    rec.setMappingQuality([60, 200, 0][(i + round) % 3]);
                }
                if round & 1 != 0 {
                    rec.setAttribute(SAMTag::MC, SAMTagValue::String("7M".into()))?;
                }
                if round & 2 != 0 {
                    rec.setAttribute(SAMTag::MQ, SAMTagValue::Integer(300 * i as i32))?;
                }
                if round & 4 != 0 {
                    rec.setAttribute(SAMTag::NM, SAMTagValue::Integer(i as i32))?;
                    rec.setAttribute(SAMTag::AS, SAMTagValue::Integer(-1))?;
                }
                let mut bytes = Vec::new();
                BAMRecordCodec::new(header.clone()).encodeTo(&mut rec, &mut bytes)?;
                group.push(bytes);
            }
            encoded.push(group);
        }
    }
    let run = |groups: &[Vec<Vec<u8>>], cigar, ignore, packed| {
        let mut rows = groups.iter().flatten().map(|bytes| -> NativeResult<_> {
            Ok(BAMRecordCodec::decode_spill(&mut &bytes[..], &header)?.unwrap())
        });
        let mut out = Vec::new();
        let count = fix_mates_for_output(&mut rows, cigar, ignore, packed, |mut rec| {
            Ok(BAMRecordCodec::new(header.clone()).encodeTo(&mut rec, &mut out)?)
        });
        (count.map_err(|e| e.to_string()), out)
    };
    let mut fixed = 0;
    for (cigar, ignore) in [(true, true), (true, false), (false, true), (false, false)] {
        for group in &encoded {
            let group = std::slice::from_ref(group);
            let packed = run(group, cigar, ignore, true);
            fixed += packed.0.as_ref().map_or(0, |&n| n);
            assert_eq!(packed, run(group, cigar, ignore, false));
        }
        // The first error ends the stream at the same record.
        assert_eq!(
            run(&encoded, cigar, ignore, true),
            run(&encoded, cigar, ignore, false)
        );
    }
    assert!(fixed > 0);
    Ok(())
}
