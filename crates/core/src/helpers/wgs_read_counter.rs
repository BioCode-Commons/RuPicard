//! The part of WgsMetricsCollector.addInfo that looks at single bases, done read by read.
//!
//! Picard lists the reads at every position and then goes through each list. Here a read adds its
//! bases to the counts of the positions it covers when the locus iterator accepts it, and
//! `addInfo` only adds up the counts of a finished position. The entry on CollectWgsMetrics in
//! docs/EQUIVALENCES.md says why the results are equal.
#![allow(non_snake_case)]

use crate::helpers::exceptions::record_error;
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord, SAMRecordError,
    util::{LocusCounter, RecordAndOffset, SequenceUtil, fast_hash::FastHashMap},
};
use rupicard_jdk::java::lang::throwable::JavaException;
use std::{
    hash::{Hash, Hasher},
    sync::Arc,
};

/// Bases up to this quality are not counted at all.
pub const LOWEST_QUALITY: i32 = 2;

/// The counts of one position.
#[derive(Default)]
pub struct WgsPileup {
    /// The qualities above LOWEST_QUALITY, in the order of the reads, as far as the coverage cap.
    pub qualities: Vec<u8>,
    /// Bases which count as coverage. No two of them come from reads of one name.
    pub pileup: i32,
    /// Bases of sufficient quality whose read name was already counted.
    pub overlaps: i32,
    /// What Picard throws when it comes to the first base without a value. Later reads are not
    /// counted.
    pub failure: Option<Box<JavaException>>,
}

/// Reads are equal if their names are.
struct ReadName(Arc<SAMRecord>);
#[expect(
    clippy::disallowed_methods,
    reason = "`count` reports a name that cannot be read"
)]
impl PartialEq for ReadName {
    fn eq(&self, other: &Self) -> bool {
        self.0.getReadName() == other.0.getReadName()
    }
}
impl Eq for ReadName {}
#[expect(
    clippy::disallowed_methods,
    reason = "`count` reports a name that cannot be read"
)]
impl Hash for ReadName {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.0.getReadName().hash(state);
    }
}

/// A read which may overlap later reads of its name, and its last position.
struct ActiveRead {
    record: Arc<SAMRecord>,
    end: i32,
}
impl ActiveRead {
    // Equivalence: EQP-WGS-COUNTS
    /// Whether addInfo puts the name of this read into its set at the position.
    #[expect(
        clippy::disallowed_methods,
        reason = "`count` has reported a base without a value"
    )]
    fn is_named_at(&self, position: i32, minimum_quality: i32) -> bool {
        if position > self.end {
            return false;
        }
        let blocks = self.record.getAlignmentBlocks().unwrap_or_default();
        let next = blocks.partition_point(|b| b.getReferenceStart() <= position);
        let Some(block) = next.checked_sub(1).map(|i| &blocks[i]) else {
            return false;
        };
        let distance = position - block.getReferenceStart();
        if distance >= block.getLength() {
            return false;
        }
        let offset = (block.getReadStart() - 1 + distance) as usize;
        let value = |array: Option<&[u8]>| array.and_then(|a| a.get(offset).copied());
        let quality = value(self.record.getBaseQualities());
        quality.is_some_and(|q| is_sufficient(q, minimum_quality))
            && value(self.record.getReadBases()).is_some_and(|b| !SequenceUtil::isNoCall(b))
    }
}

fn is_sufficient(quality: u8, minimum: i32) -> bool {
    let quality = i32::from(quality as i8);
    quality > LOWEST_QUALITY && quality >= minimum
}

// Equivalence: EQP-WGS-COUNTS
/// Counts for one run of the command.
pub struct WgsReadCounter {
    minimum_quality: i32,
    coverage_cap: i32,
    /// The accepted reads by name, at least those which reach a position not yet returned.
    // Keep the latest read inline. Only overlapping reads of the same
    // name need storage for their predecessors.
    active: FastHashMap<ReadName, (ActiveRead, Vec<ActiveRead>)>,
    /// Look for finished reads when there are this many names.
    clean_at: usize,
    pub(crate) batches: Option<super::wgs_threads::Shared>,
}

const FEWEST_NAMES: usize = 1024;

impl WgsReadCounter {
    pub fn new(minimum_quality: i32, coverage_cap: i32) -> Self {
        Self {
            minimum_quality,
            coverage_cap,
            active: FastHashMap::default(),
            clean_at: FEWEST_NAMES,
            batches: None,
        }
    }

    /// Enter a read and return the earlier ones of its name which reach `first`, or none if every
    /// position counted so far has been returned.
    fn enter(&mut self, record: &Arc<SAMRecord>, first: Option<i32>) -> &[ActiveRead] {
        // The iterator has already used this value.
        let end = record.getAlignmentEnd().unwrap_or(i32::MAX);
        let first = first.unwrap_or_else(|| {
            self.active.clear();
            self.clean_at = FEWEST_NAMES;
            i32::MIN
        });
        if self.active.len() >= self.clean_at {
            self.active.retain(|_, (latest, earlier)| {
                latest.end >= first || earlier.iter().any(|r| r.end >= first)
            });
            self.clean_at = FEWEST_NAMES.max(2 * self.active.len());
        }
        use std::collections::hash_map::Entry;
        let read = ActiveRead {
            record: Arc::clone(record),
            end,
        };
        match self.active.entry(ReadName(Arc::clone(record))) {
            Entry::Vacant(entry) => {
                entry.insert((read, Vec::new()));
                &[]
            }
            Entry::Occupied(entry) => {
                let (latest, earlier) = entry.into_mut();
                earlier.retain(|r| r.end >= first);
                let previous = std::mem::replace(latest, read);
                if previous.end >= first {
                    earlier.push(previous);
                }
                earlier
            }
        }
    }
}

impl LocusCounter for WgsReadCounter {
    type Counts = WgsPileup;

    fn clear(counts: &mut WgsPileup) {
        counts.qualities.clear();
        counts.pileup = 0;
        counts.overlaps = 0;
        counts.failure = None;
    }

    fn defer(&mut self, record: &Arc<SAMRecord>, first: Option<i32>) -> bool {
        let Some(batches) = &self.batches else {
            return false;
        };
        if !batches.borrow_mut().defer(record, first) {
            return false;
        }
        if first.is_none() && !self.active.is_empty() {
            // The first deferred read after direct counting also begins
            // a new name set, just as enter() would do.
            self.active.clear();
            self.clean_at = FEWEST_NAMES;
        }
        true
    }

    fn resume(&mut self) -> Vec<Arc<SAMRecord>> {
        self.batches
            .as_ref()
            .map(|b| b.borrow_mut().resume())
            .unwrap_or_default()
    }

    fn count<'r>(
        &'r mut self,
        record: &'r Arc<SAMRecord>,
        first: Option<i32>,
    ) -> impl FnMut(i32, i32, &mut WgsPileup) {
        let minimum = self.minimum_quality;
        let cap = self.coverage_cap;
        let earlier = self.enter(record, first);
        // addInfo reads the name of a base that it counts.
        let unreadable = record.checkReadName().err();
        let earlier_end = if unreadable.is_some() {
            i32::MAX
        } else {
            earlier.iter().map(|r| r.end).max().unwrap_or(i32::MIN)
        };
        // Borrow both slices for the duration of this read. A later overlap
        // can still ask is_named_at for decoded arrays in the ordinary way.
        let packed = record.packed_bases_and_qualities();
        #[expect(
            clippy::disallowed_methods,
            reason = "the closure below reports a base without a value"
        )]
        let (bases, qualities) = packed.unwrap_or_else(|| {
            (
                record.getReadBases().unwrap_or_default(),
                record.getBaseQualities().unwrap_or_default(),
            )
        });
        move |offset, position, counts| {
            if counts.failure.is_some() {
                return;
            }
            let Some(&quality) = qualities.get(offset as usize) else {
                counts.failure = missing(record, offset, |b| b.getBaseQuality());
                return;
            };
            if i32::from(quality as i8) <= LOWEST_QUALITY {
                return;
            }
            if (counts.qualities.len() as i32) < cap {
                counts.qualities.push(quality);
            }
            let sufficient = is_sufficient(quality, minimum);
            let i = offset as usize;
            let called = if packed.is_some() {
                // The quality lookup above bounds i. Only code 15 (N) is a
                // no-call in the BAM alphabet, including code 0 (=).
                let pair = bases[i / 2];
                let code = if i.is_multiple_of(2) {
                    pair >> 4
                } else {
                    pair & 15
                };
                code != 15
            } else if let Some(&base) = bases.get(i) {
                !SequenceUtil::isNoCall(base)
            } else {
                if sufficient {
                    counts.failure = missing(record, offset, |b| b.getReadBase());
                }
                return;
            };
            let counted = sufficient & called;
            if position > earlier_end {
                counts.pileup += i32::from(counted);
                return;
            }
            if !counted {
                return;
            }
            if let Some(e) = &unreadable {
                counts.failure = Some(Box::new(record_error(e.clone())));
                return;
            }
            // The latest read reaches furthest as a rule.
            if earlier
                .iter()
                .rev()
                .any(|r| r.is_named_at(position, minimum))
            {
                counts.overlaps += 1;
            } else {
                counts.pileup += 1;
            }
        }
    }
}

/// The exception that RecordAndOffset's getter throws for this base.
#[cold]
fn missing(
    record: &Arc<SAMRecord>,
    offset: i32,
    getter: fn(&RecordAndOffset) -> Result<i8, SAMRecordError>,
) -> Option<Box<JavaException>> {
    let failure = getter(&RecordAndOffset::new(Arc::clone(record), offset)).err()?;
    Some(Box::new(record_error(failure)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::samtools::{BAMRecordCodec, SAMFileHeader, SAMSequenceRecord};
    use std::collections::{BTreeMap, HashSet};

    /// Quality histogram, excluded by quality, excluded by overlap, pile-up and depth.
    type Counted = Result<(Vec<u8>, i32, i32, i32, i32), JavaException>;

    /// Picard's loop over the reads of one position.
    fn picard(reads: &[RecordAndOffset], minimum: i32, cap: i32) -> Counted {
        let mut names = HashSet::new();
        let (mut histogram, mut low, mut overlaps) = (Vec::new(), 0, 0);
        let (mut pileup, mut depth) = (0, 0);
        for read in reads {
            let quality = i32::from(read.getBaseQuality().map_err(record_error)?);
            if quality <= 2 {
                low += 1;
                continue;
            }
            if depth < cap {
                histogram.push(quality as u8);
                depth += 1;
            }
            if quality < minimum
                || SequenceUtil::isNoCall(read.getReadBase().map_err(record_error)? as u8)
            {
                low += 1;
                continue;
            }
            if !names.insert(read.getReadName().map_err(record_error)?) {
                overlaps += 1;
                continue;
            }
            pileup += 1;
        }
        Ok((histogram, low, overlaps, pileup, depth))
    }

    #[test]
    fn counts_equal_the_loop_of_picard() {
        let mut state = 7_u64;
        let mut random = move |n: usize| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            (state >> 33) as usize % n
        };
        let mut header = SAMFileHeader::new();
        header
            .addSequence(SAMSequenceRecord::new("c", 1000).unwrap())
            .unwrap();
        let header = Arc::new(header);
        let cigars = ["12M", "4M3D8M", "5M2I5M", "3S9M", "2M60N10M", "6M1D1M1D5M"];
        let (mut failures, mut overlaps) = (0, 0);
        for round in 0..300 {
            let (minimum, cap) = ([0, 3, 20][random(3)], [1, 3, 100][random(3)]);
            let mut counter = WgsReadCounter::new(minimum, cap);
            let mut lists = BTreeMap::<i32, Vec<RecordAndOffset>>::new();
            let mut counts = BTreeMap::<i32, WgsPileup>::new();
            // The positions returned already. Each may come again after the others.
            let mut returned = Vec::new();
            let (mut start, mut first) = (100, None);
            for _ in 0..40 {
                start += random(4) as i32;
                if random(15) == 0 {
                    // The accumulator became empty, and the next read begins before its end.
                    let counted = std::mem::take(&mut counts);
                    returned.extend(std::mem::take(&mut lists).into_iter().zip(counted));
                    (start, first) = (start - 10, None);
                }
                let mut record = SAMRecord::new(Some(Arc::clone(&header)));
                record.setReferenceIndex(0).unwrap();
                record.setAlignmentStart(start);
                record.setReadName(["a", "b", "c", "d", "e"].get(random(6)).copied());
                record.setCigarString(Some(cigars[random(cigars.len())]));
                let bases = (0..12).map(|_| b"ACGTN."[random(6)]).collect::<Vec<_>>();
                record.setReadBases(Some(bases));
                let length = if round % 3 == 0 && random(20) == 0 {
                    5
                } else {
                    12
                };
                let qualities = (0..length).map(|_| [0, 2, 3, 19, 20, 40, 200][random(7)]);
                record.setBaseQualities(Some(qualities.collect::<Vec<u8>>()));
                let record = Arc::new(record);
                let mut count = counter.count(&record, first.map(|()| start));
                first = Some(());
                for block in record.getAlignmentBlocks().unwrap() {
                    for i in 0..block.getLength() {
                        let offset = block.getReadStart() - 1 + i;
                        let position = block.getReferenceStart() + i;
                        let base = RecordAndOffset::new(Arc::clone(&record), offset);
                        lists.entry(position).or_default().push(base);
                        count(offset, position, counts.entry(position).or_default());
                    }
                }
            }
            returned.extend(lists.into_iter().zip(counts));
            for ((position, reads), (counted_position, counts)) in returned {
                assert_eq!(position, counted_position);
                match picard(&reads, minimum, cap) {
                    Ok(expected) => {
                        assert!(counts.failure.is_none());
                        let low = reads.len() as i32 - counts.pileup - counts.overlaps;
                        let depth = counts.qualities.len() as i32;
                        let found = (
                            counts.qualities.clone(),
                            low,
                            counts.overlaps,
                            counts.pileup,
                            depth,
                        );
                        assert_eq!(found, expected, "position {position} of round {round}");
                        overlaps += counts.overlaps;
                    }
                    Err(expected) => {
                        let found = counts.failure.as_ref().expect("Picard fails here");
                        assert_eq!(found.class, expected.class);
                        assert_eq!(found.message, expected.message);
                        failures += 1;
                    }
                }
            }
        }
        assert!(failures > 100 && overlaps > 1000, "{failures} {overlaps}");
    }

    /// Observed with Picard and VALIDATION_STRINGENCY=SILENT: the lengths of the record are wrong,
    /// and the first base fails with the error of BAMRecord.
    #[test]
    fn a_damaged_record_fails_like_its_getters() {
        let mut header = SAMFileHeader::new();
        let sequence = SAMSequenceRecord::new("c", 2).unwrap();
        header.addSequence(sequence).unwrap();
        let header = Arc::new(header);
        let mut data = b"r\0".to_vec();
        data.extend_from_slice(&32_i32.to_le_bytes());
        data.extend_from_slice(&[0x11, 30, 30]);
        for (length, class, message) in [
            (-1, "java.lang.NegativeArraySizeException", "-1"),
            (
                4,
                "java.lang.ArrayIndexOutOfBoundsException",
                "arraycopy: last source index 12 out of bounds for byte[9]",
            ),
        ] {
            let mut frame = (32 + data.len() as i32).to_le_bytes().to_vec();
            for field in [0_i32, 0, (60 << 8) | 2, 1, length, -1, -1, 0] {
                frame.extend_from_slice(&field.to_le_bytes());
            }
            frame.extend_from_slice(&data);
            let record = BAMRecordCodec::decode_spill(&mut frame.as_slice(), &header);
            let record = Arc::new(record.unwrap().unwrap());
            let mut counter = WgsReadCounter::new(20, 250);
            let mut counts = WgsPileup::default();
            counter.count(&record, None)(0, 1, &mut counts);
            let failure = counts.failure.unwrap();
            assert_eq!(failure.class, class);
            assert_eq!(failure.message, Some(message.into()));
        }
    }

    /// Finished reads go when there are FEWEST_NAMES names. Reads which end at `first` stay.
    #[test]
    fn clean_up_keeps_the_reads_which_reach_first() {
        const ENDING_AT_200: usize = 600;
        let mut header = SAMFileHeader::new();
        header
            .addSequence(SAMSequenceRecord::new("c", 1000).unwrap())
            .unwrap();
        let header = Arc::new(header);
        let read = |name: usize, start: i32, length: usize| {
            let mut record = SAMRecord::new(Some(Arc::clone(&header)));
            record.setReferenceIndex(0).unwrap();
            record.setAlignmentStart(start);
            record.setReadName(Some(format!("r{name}").as_str()));
            record.setCigarString(Some(format!("{length}M").as_str()));
            record.setReadBases(Some(vec![b'A'; length]));
            record.setBaseQualities(Some(vec![30; length]));
            Arc::new(record)
        };
        // For each position from 200 on Picard's list of reads and the counts.
        let enter =
            |counter: &mut WgsReadCounter,
             record: Arc<SAMRecord>,
             first: Option<i32>,
             positions: &mut BTreeMap<i32, (Vec<RecordAndOffset>, WgsPileup)>| {
                let mut count = counter.count(&record, first);
                let start = record.getAlignmentStart();
                for position in start.max(200)..=record.getAlignmentEnd().unwrap() {
                    let offset = position - start;
                    let (reads, counts) = positions.entry(position).or_default();
                    reads.push(RecordAndOffset::new(Arc::clone(&record), offset));
                    count(offset, position, counts);
                }
            };
        let mut counter = WgsReadCounter::new(20, i32::MAX);
        let mut positions = BTreeMap::new();
        let finished = FEWEST_NAMES - ENDING_AT_200;
        for name in 0..FEWEST_NAMES {
            let start = if name < finished { 100 } else { 101 };
            let first = (name > 0).then_some(100);
            enter(&mut counter, read(name, start, 100), first, &mut positions);
        }
        assert_eq!(counter.active.len(), FEWEST_NAMES);
        for name in 0..FEWEST_NAMES {
            enter(&mut counter, read(name, 200, 10), Some(200), &mut positions);
            if name == 0 {
                assert_eq!(counter.active.len(), ENDING_AT_200 + 1);
                assert_eq!(counter.clean_at, 2 * ENDING_AT_200);
            }
        }
        // Only an empty accumulator sets the number back.
        assert!(counter.clean_at > FEWEST_NAMES);
        assert_eq!(positions.len(), 10);
        for (position, (reads, counts)) in positions {
            let (histogram, _, overlaps, pileup, _) = picard(&reads, 20, i32::MAX).unwrap();
            let expected = if position == 200 { ENDING_AT_200 } else { 0 };
            assert_eq!(overlaps, expected as i32);
            let found = (counts.qualities, counts.overlaps, counts.pileup);
            assert_eq!(found, (histogram, overlaps, pileup), "position {position}");
        }
        // The accumulator became empty: nothing is left of the reads and their number.
        enter(&mut counter, read(0, 200, 10), None, &mut BTreeMap::new());
        assert_eq!((counter.active.len(), counter.clean_at), (1, FEWEST_NAMES));
    }
}
