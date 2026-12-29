//! Count only completed positions on the pool. Input, the accumulation cap,
//! reference traversal, progress and all fallible observations stay on the caller.

use super::wgs_read_counter::{LOWEST_QUALITY, WgsReadCounter};
use crate::picard::analysis::abstract_wgs_metrics_collector::AbstractWgsMetricsCollector;
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord,
    util::{
        SequenceUtil,
        fast_hash::FastHashMap,
        parallelism::{self, Ordered},
    },
};
use std::{cell::RefCell, rc::Rc, sync::Arc};

pub(crate) type Shared = Rc<RefCell<Batches>>;

const READS: usize = 1024;
const SPAN: usize = if cfg!(test) { 16 } else { 16384 };
const BYTES: usize = 256 * 1024;

pub(crate) fn start(counter: &mut WgsReadCounter, collector: &mut AbstractWgsMetricsCollector) {
    let batches = Rc::new(RefCell::new(Batches {
        min: collector.collectWgsMetrics.borrow().MINIMUM_BASE_QUALITY,
        cap: collector.coverageCap,
        ..Default::default()
    }));
    collector.batches = Some(batches.clone());
    counter.batches = Some(batches);
}

// Equivalence: EQP-WGS-BATCHES
#[derive(Default)]
pub(crate) struct Batches {
    min: i32,
    cap: i32,
    reads: Vec<Arc<SAMRecord>>,
    bytes: usize,
    index: i32,
    end: i32,
    serial: bool,
    positions: Positions,
    jobs: Ordered<Sums>,
    total: Sums,
}

#[derive(Default)]
struct Positions {
    first: i32,
    wanted: Vec<bool>,
}

impl Batches {
    pub(crate) fn defer(&mut self, record: &Arc<SAMRecord>, first: Option<i32>) -> bool {
        // After a replay, every remaining position in the accumulator
        // has direct counts. Resume batching only after the last of those
        // positions has been consumed, even on the same contig.
        if first.is_none() {
            self.serial = false;
        } else if self.serial {
            return false;
        }
        let start = record.getAlignmentStart();
        let index = record.getReferenceIndex().unwrap_or(-1);
        if first.is_none() && (self.index != index || start <= self.end) {
            self.send(None);
        }
        self.index = index;
        let accepted = self.accept(record, first);
        if !accepted {
            // Complete the emitted prefix, then let the iterator count the
            // live suffix normally before it adds the exceptional record.
            self.send(first);
            self.serial = true;
        }
        accepted
    }

    fn accept(&mut self, record: &Arc<SAMRecord>, first: Option<i32>) -> bool {
        let start = record.getAlignmentStart();
        let Ok(end) = record.getAlignmentEnd() else {
            return false;
        };
        if start < first.unwrap_or(1)
            || end < start
            || end == i32::MAX
            || end - start > 4096
            || record
                .getVariableBinaryRepresentation()
                .is_none_or(|bytes| bytes.len() > 4096)
            || record.checkReadName().is_err()
        {
            return false;
        }
        let Ok(blocks) = record.getAlignmentBlocks() else {
            return false;
        };
        let Some((_, bases, qualities)) = fields(record) else {
            return false;
        };
        if blocks.is_empty()
            || blocks.len() > 32
            || qualities.len() > 4096
            || qualities.contains(&127)
            || bases.len() != qualities.len()
        {
            return false;
        }
        let mut next = start;
        for block in blocks {
            let offset = block.getReadStart().wrapping_sub(1);
            let length = block.getLength();
            let at = block.getReferenceStart();
            if at < next
                || length <= 0
                || length > end - at + 1
                || offset < 0
                || offset > qualities.len() as i32 - length
            {
                return false;
            }
            next = at + length;
        }
        let cost = weight(record);
        if self.reads.len() == READS || self.bytes + cost > BYTES {
            self.send(first);
            if self.reads.len() == READS || self.bytes + cost > BYTES {
                return false;
            }
        }
        self.end = self.end.max(end);
        self.bytes += cost;
        self.reads.push(record.clone());
        true
    }

    pub(crate) fn resume(&mut self) -> Vec<Arc<SAMRecord>> {
        std::mem::take(&mut self.reads)
    }

    /// Called only for an emitted position with reads and a called reference.
    pub(crate) fn locus(&mut self, position: i32) -> bool {
        if self.serial {
            return false;
        }
        if !self.positions.wanted.is_empty() && position - self.positions.first >= SPAN as i32 {
            self.send(Some(position));
        }
        if self.positions.wanted.is_empty() {
            self.positions.first = position;
        }
        self.positions
            .wanted
            .resize((position - self.positions.first) as usize, false);
        self.positions.wanted.push(true);
        true
    }

    fn send(&mut self, first: Option<i32>) {
        if !self.positions.wanted.is_empty() {
            if self.jobs.len() >= parallelism::threads().min(8) {
                self.receive();
            }
            let mut batch = Batch::default();
            for read in &self.reads {
                batch.pack(read);
            }
            let positions = std::mem::take(&mut self.positions);
            let (min, cap) = (self.min, self.cap);
            self.jobs.submit(move || batch.count(positions, min, cap));
        }
        self.bytes = 0;
        self.end = 0;
        self.reads.retain(|r| {
            let end = r.getAlignmentEnd().expect("checked alignment");
            if first.is_none_or(|at| end < at) {
                return false;
            }
            self.end = self.end.max(end);
            self.bytes += weight(r);
            true
        });
    }

    fn receive(&mut self) {
        let sums = self.jobs.take().expect("outstanding batch");
        self.total.add(&sums);
    }

    pub(crate) fn finish(&mut self, collector: &mut AbstractWgsMetricsCollector) {
        self.send(None);
        while !self.jobs.is_empty() {
            self.receive();
        }
        self.total.apply(collector);
    }
}

/// The name, the bases and the qualities of a read. `None` if one of them is missing or cannot be
/// decoded. A read that gives none can still go to the direct path: the library works out the
/// errors of these three at every call, not only at the first.
fn fields(read: &SAMRecord) -> Option<(&str, &[u8], &[u8])> {
    Some((
        read.tryGetReadName().ok()??,
        read.tryGetReadBases().ok()??,
        read.tryGetBaseQualities().ok()??,
    ))
}

/// Of a read that `accept` has taken.
fn weight(r: &SAMRecord) -> usize {
    let (name, _, qualities) = fields(r).unwrap();
    name.len() + 2 * qualities.len() + 48 * r.getAlignmentBlocks().unwrap().len()
}

#[derive(Default)]
struct Batch {
    data: Vec<u8>,
    blocks: Vec<Block>,
}
struct Block {
    start: i32,
    length: usize,
    bases: usize,
    qualities: usize,
    name: std::ops::Range<usize>,
}

#[derive(Default, Clone, Copy)]
struct Depth {
    high: usize,
    all: usize,
}

impl Batch {
    fn pack(&mut self, read: &SAMRecord) {
        let (read_name, read_bases, read_qualities) = fields(read).unwrap();
        let start = self.data.len();
        self.data.extend_from_slice(read_name.as_bytes());
        let name = start..self.data.len();
        let bases = self.data.len();
        self.data.extend_from_slice(read_bases);
        let qualities = self.data.len();
        self.data.extend_from_slice(read_qualities);
        for block in read.getAlignmentBlocks().unwrap() {
            let offset = (block.getReadStart() - 1) as usize;
            self.blocks.push(Block {
                start: block.getReferenceStart(),
                length: block.getLength() as usize,
                bases: bases + offset,
                qualities: qualities + offset,
                name: name.clone(),
            });
        }
    }

    fn count(self, positions: Positions, min: i32, cap: i32) -> Sums {
        let mut sums = Sums::default();
        let mut depths = vec![Depth::default(); positions.wanted.len()];
        let mut names = FastHashMap::default();
        let mut previous = vec![None; self.blocks.len()];
        let high = |block: &Block, i: usize| {
            let q = self.data[block.qualities + i];
            i32::from(q as i8) > LOWEST_QUALITY
                && i32::from(q as i8) >= min
                && !SequenceUtil::isNoCall(self.data[block.bases + i])
        };
        for (id, block) in self.blocks.iter().enumerate() {
            let begin = block.start.max(positions.first);
            let last = (block.start + block.length as i32 - 1)
                .min(positions.first + (depths.len() - 1) as i32);
            if begin > last {
                continue;
            }
            previous[id] = names.insert(&self.data[block.name.clone()], id);
            let start = (begin - positions.first) as usize;
            let end = (last - positions.first) as usize;
            for (j, depth) in depths[start..=end].iter_mut().enumerate() {
                if !positions.wanted[start + j] {
                    continue;
                }
                let i = (begin - block.start) as usize + j;
                let q = self.data[block.qualities + i];
                if i32::from(q as i8) > LOWEST_QUALITY && depth.all < cap as usize {
                    sums.qualities[q as usize] += 1;
                    depth.all += 1;
                }
                if !high(block, i) {
                    sums.low += 1;
                    continue;
                }
                let mut earlier = previous[id];
                while let Some(k) = earlier {
                    let other = &self.blocks[k];
                    let offset = (begin + j as i32 - other.start) as usize;
                    if offset < other.length && high(other, offset) {
                        break;
                    }
                    earlier = previous[k];
                }
                if earlier.is_some() {
                    sums.overlap += 1;
                } else if depth.high == cap as usize {
                    sums.capping += 1;
                } else {
                    depth.high += 1;
                }
            }
        }
        for (depth, wanted) in depths.into_iter().zip(positions.wanted) {
            if wanted {
                increment(&mut sums.high, depth.high);
                increment(&mut sums.depth, depth.all);
            }
        }
        sums
    }
}

fn increment(v: &mut Vec<i64>, i: usize) {
    if v.len() <= i {
        v.resize(i + 1, 0);
    }
    v[i] += 1;
}

struct Sums {
    high: Vec<i64>,
    depth: Vec<i64>,
    qualities: [i64; 127],
    low: i64,
    overlap: i64,
    capping: i64,
}
impl Default for Sums {
    fn default() -> Self {
        Self {
            high: Vec::new(),
            depth: Vec::new(),
            qualities: [0; 127],
            low: 0,
            overlap: 0,
            capping: 0,
        }
    }
}
fn add(dst: &mut [i64], src: &[i64]) {
    for (a, b) in dst.iter_mut().zip(src) {
        *a = a.wrapping_add(*b);
    }
}
impl Sums {
    fn add(&mut self, other: &Self) {
        self.high.resize(self.high.len().max(other.high.len()), 0);
        self.depth
            .resize(self.depth.len().max(other.depth.len()), 0);
        add(&mut self.high, &other.high);
        add(&mut self.depth, &other.depth);
        add(&mut self.qualities, &other.qualities);
        self.low = self.low.wrapping_add(other.low);
        self.overlap = self.overlap.wrapping_add(other.overlap);
        self.capping = self.capping.wrapping_add(other.capping);
    }
    fn apply(&self, c: &mut AbstractWgsMetricsCollector) {
        add(&mut c.highQualityDepthHistogramArray, &self.high);
        add(&mut c.unfilteredDepthHistogramArray, &self.depth);
        add(&mut c.unfilteredBaseQHistogramArray, &self.qualities);
        c.basesExcludedByBaseq = c.basesExcludedByBaseq.wrapping_add(self.low);
        c.basesExcludedByOverlap = c.basesExcludedByOverlap.wrapping_add(self.overlap);
        c.basesExcludedByCapping = c.basesExcludedByCapping.wrapping_add(self.capping);
    }
}

// FastWgsMetricsCollector uses the reference positions of BEGIN blocks for
// base counts, but the iterator's positions for *depth* histograms. In
// particular an END can be masked out and a BEGIN can be one locus early.
use crate::picard::analysis::counter_manager::Counter;
use ruhtsjdk::htsjdk::samtools::{reference::ReferenceSequence, util::EdgingRecordAndOffset};

#[derive(Default)]
struct Edges {
    first: i32,
    last: i32,
    through: i32,
    emit: Vec<bool>,
    blocks: Vec<(i32, std::ops::Range<usize>)>,
    bases: Vec<Observation>,
}

#[derive(Clone, Copy)]
struct Observation {
    quality: u8,
    called: bool,
    overlap: bool,
    masked: bool,
}

struct Finished {
    sums: Sums,
    first: i32,
    depths: Vec<Depth>,
}

impl Edges {
    /// Split before the next event position. Keep every suffix in event
    /// order, including observations at positions outside the interval mask.
    fn split(&mut self, boundary: i32) -> Self {
        let mut next = Self {
            first: boundary,
            through: self.through,
            ..Self::default()
        };
        for (at, range) in &self.blocks {
            let skip = boundary.saturating_sub(*at).max(0) as usize;
            if skip < range.len() {
                let from = next.bases.len();
                next.bases
                    .extend_from_slice(&self.bases[range.start + skip..range.end]);
                next.blocks
                    .push(((*at).max(boundary), from..next.bases.len()));
            }
        }
        self.through = self.through.min(boundary - 1);
        std::mem::replace(self, next)
    }

    fn count(self, min: i32, cap: usize) -> Finished {
        let mut sums = Sums::default();
        let mut depths =
            vec![Depth::default(); (self.through.max(self.last) - self.first + 1) as usize];
        for (start, range) in self.blocks {
            let first = (start - self.first) as usize;
            if first >= depths.len() {
                continue;
            }
            for (depth, base) in depths[first..].iter_mut().zip(&self.bases[range]) {
                if base.masked {
                    continue;
                }
                let quality = i32::from(base.quality as i8);
                if quality > LOWEST_QUALITY && depth.all < cap {
                    sums.qualities[quality as usize] += 1;
                    depth.all += 1;
                }
                if quality <= LOWEST_QUALITY || quality < min || !base.called {
                    sums.low += 1;
                } else if base.overlap {
                    sums.overlap += 1;
                } else {
                    depth.high += 1;
                }
            }
        }
        for (d, emit) in depths.iter().zip(self.emit) {
            if emit {
                sums.capping += d.high.saturating_sub(cap) as i64;
                increment(&mut sums.high, d.high.min(cap));
                increment(&mut sums.depth, d.all);
            }
        }
        Finished {
            first: self.first,
            sums,
            depths,
        }
    }
}

// Equivalence: EQP-WGS-BATCHES
pub(crate) struct EdgeBatches {
    pending: Edges,
    jobs: Ordered<Finished>,
    high: Counter,
    all: Counter,
    min: i32,
    cap: usize,
}

impl EdgeBatches {
    pub(crate) fn new(c: &AbstractWgsMetricsCollector, high: Counter, all: Counter) -> Self {
        Self {
            pending: Edges::default(),
            jobs: Ordered::new(),
            high,
            all,
            min: c.collectWgsMetrics.borrow().MINIMUM_BASE_QUALITY,
            cap: c.coverageCap as usize,
        }
    }

    pub(crate) fn begin_locus(
        &mut self,
        c: &mut AbstractWgsMetricsCollector,
        position: i32,
    ) -> bool {
        if position <= self.pending.last || self.high.get(position).is_err() {
            return false;
        }
        if self.pending.first == 0 {
            self.pending.first = position;
        }
        if position - self.pending.first >= SPAN as i32
            || self.pending.bases.len() >= BYTES / 2
            || self.pending.blocks.len() >= READS
        {
            let batch = self.pending.split(position);
            self.submit(c, batch);
        }
        self.pending.last = position;
        true
    }

    pub(crate) fn end_locus(&mut self, called: bool) {
        let p = &mut self.pending;
        p.emit.resize((p.last - p.first) as usize, false);
        p.emit.push(called);
    }

    /// Check the base loop before deferring a BEGIN. On a miss the original
    /// processRecord executes. The caller checks the record hash once.
    pub(crate) fn begin_read(
        &mut self,
        edge: &EdgingRecordAndOffset,
        reference: Option<&ReferenceSequence>,
        mut overlaps: impl FnMut(i32, i32) -> Option<bool>,
    ) -> Option<()> {
        let p = &mut self.pending;
        let n = usize::try_from(edge.getLength()).ok()?;
        let at = edge.getRefPos();
        let last = at.checked_add(edge.getLength())?.checked_sub(1)?;
        if n == 0
            || n > 4096
            || at < p.last
            || at - p.last > 1
            || p.bases.len() + n > BYTES
            || p.blocks.len() >= READS * 2
            || self.high.get(last).is_err()
        {
            return None;
        }
        let offset = usize::try_from(edge.getOffset()).ok()?;
        let reference = reference?
            .getBases()
            .get((at - 1) as usize..last as usize)?;
        let qualities = edge.getBaseQualities().ok()??.get(offset..offset + n)?;
        let bases = edge.getRecord().tryGetReadBases().ok()??;
        let bases = bases.get(offset..offset + n)?;
        if qualities.contains(&127) {
            return None;
        }
        let from = p.bases.len();
        for i in 0..n {
            let Some(overlap) = overlaps(at + i as i32, self.min) else {
                p.bases.truncate(from);
                return None;
            };
            p.bases.push(Observation {
                quality: qualities[i],
                called: !SequenceUtil::isNoCall(bases[i]),
                overlap,
                masked: SequenceUtil::isNoCall(reference[i]),
            });
        }
        p.blocks.push((at, from..p.bases.len()));
        p.through = p.through.max(last);
        Some(())
    }

    fn submit(&mut self, c: &mut AbstractWgsMetricsCollector, batch: Edges) {
        if self.jobs.len() >= parallelism::threads().min(8) {
            self.receive(c);
        }
        let (min, cap) = (self.min, self.cap);
        self.jobs.submit(move || batch.count(min, cap));
    }

    fn receive(&mut self, c: &mut AbstractWgsMetricsCollector) {
        let result = self.jobs.take().expect("outstanding edge batch");
        result.sums.apply(c);
        // CounterManager may already have moved on. Only the part still in
        // its window can ever be seen by a later out-of-order locus.
        self.high
            .restore(result.first, result.depths.iter().map(|d| d.high as i32));
        self.all
            .restore(result.first, result.depths.iter().map(|d| d.all as i32));
    }

    pub(crate) fn finish(&mut self, c: &mut AbstractWgsMetricsCollector) {
        let batch = std::mem::take(&mut self.pending);
        if batch.first != 0 {
            self.submit(c, batch);
        }
        while !self.jobs.is_empty() {
            self.receive(c);
        }
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::samtools::{BAMRecord, BAMRecordCodec, SAMFileHeader, SAMSequenceRecord};

    fn read(name: u8, start: i32, length: i32, quality: u8) -> Arc<SAMRecord> {
        let mut header = SAMFileHeader::new();
        header
            .addSequence(SAMSequenceRecord::new("c", 500).unwrap())
            .unwrap();
        let mut data = vec![name, 0];
        data.extend_from_slice(&(length << 4).to_le_bytes());
        data.extend(vec![0x11; (length as usize).div_ceil(2)]);
        data.extend(vec![quality; length as usize]);
        let bam = BAMRecord::new(
            Arc::new(header),
            0,
            start,
            2,
            60,
            0,
            1,
            0,
            length,
            -1,
            0,
            0,
            data,
        )
        .unwrap();
        Arc::new(bam.intoSAMRecord().unwrap())
    }

    #[test]
    fn spanning_reads_share_one_cap_and_one_name_set() {
        let mut b = Batches {
            min: 20,
            cap: 1,
            ..Batches::default()
        };
        assert!(b.defer(&read(b'a', 1, 20, 30), None));
        for p in 1..=16 {
            assert!(b.locus(p));
        }
        // A second end and a competing name both reach the new window.
        // Only the first read supplies a quality, including at the border.
        b.send(Some(17));
        assert!(b.defer(&read(b'a', 17, 4, 31), Some(17)));
        assert!(b.defer(&read(b'b', 17, 4, 32), Some(17)));
        for p in 17..=20 {
            assert!(b.locus(p));
        }
        b.send(None);
        while !b.jobs.is_empty() {
            b.receive();
        }
        assert_eq!(b.total.high, [0, 20]);
        assert_eq!(b.total.depth, [0, 20]);
        assert_eq!(b.total.qualities[30], 20);
        assert_eq!(b.total.qualities[31..], [0; 96]);
        assert_eq!(b.total.overlap, 4);
        assert_eq!(b.total.capping, 4);
    }

    /// What a record says when each field is asked for, tags included.
    fn answers(record: &SAMRecord) -> [String; 5] {
        [
            format!("{:?}", record.getAlignmentBlocks()),
            format!("{:?}", record.tryGetReadName()),
            format!("{:?}", record.tryGetReadBases()),
            format!("{:?}", record.tryGetBaseQualities()),
            format!("{:?}", record.check_fields()),
        ]
    }

    /// Some errors of a record come only once. A guard that gives up after it has seen one would
    /// leave an empty field to the direct path. So a record that `guard` has seen has to answer like
    /// one that nobody has asked. The iterators decode the alignment blocks before any guard.
    pub(crate) fn a_guard_leaves_every_error(guard: impl Fn(Arc<SAMRecord>) -> Arc<SAMRecord>) {
        let mut header = SAMFileHeader::new();
        header
            .addSequence(SAMSequenceRecord::new("c", 500).unwrap())
            .unwrap();
        let header = Arc::new(header);
        let mut errors = 0;
        // 2M, a length without a known operator, no CIGAR, and one that is longer than the record.
        let (good, unknown, none, long) = (&[32_i32][..], &[47][..], &[][..], &[32; 200][..]);
        for (name, cigar, length, tags) in [
            (2, good, 2, &b""[..]),
            (2, none, 2, b""),
            (2, unknown, 2, b""),
            (2, long, 2, b""),
            (2, good, 4, b""),
            (2, good, -1, b""),
            (2, good, i32::MIN, b""),
            (200, good, 2, b""),
            (2, good, 2, b"XXi\x01\x02"),
            (2, good, 2, b"XXZabc"),
            (2, good, 2, b"XXQ1"),
            (2, good, 2, b"XXBQ\x01\x00\x00\x00\x01"),
        ] {
            let mut data = b"r\0".to_vec();
            // Of the long CIGAR only the first operator is there.
            for operator in cigar.iter().take(1) {
                data.extend_from_slice(&operator.to_le_bytes());
            }
            data.extend_from_slice(&[0x11, 30, 30]);
            data.extend_from_slice(tags);
            let mut frame = (32 + data.len() as i32).to_le_bytes().to_vec();
            let operators = cigar.len() as i32;
            for field in [0_i32, 0, (60 << 8) | name, operators, length, -1, -1, 0] {
                frame.extend_from_slice(&field.to_le_bytes());
            }
            frame.extend_from_slice(&data);
            let record = || {
                let record = BAMRecordCodec::decode_spill(&mut frame.as_slice(), &header);
                Arc::new(record.unwrap().unwrap())
            };
            let expected = answers(&record());
            let seen = record();
            let _ = seen.getAlignmentBlocks();
            assert_eq!(answers(&guard(seen)), expected);
            errors += usize::from(expected.iter().any(|a| a.starts_with("Err")));
        }
        assert_eq!(errors, 10);
    }

    #[test]
    fn a_batch_leaves_every_error_to_the_direct_path() {
        a_guard_leaves_every_error(|record| {
            let mut b = Batches {
                min: 20,
                cap: 1,
                ..Batches::default()
            };
            if b.defer(&record, None) {
                return b.resume().remove(0);
            }
            record
        });
    }

    #[test]
    fn direct_counts_must_drain_before_the_next_batch() {
        let mut b = Batches {
            min: 20,
            cap: 1,
            ..Batches::default()
        };
        assert!(b.defer(&read(b'a', 1, 20, 30), None));
        assert!(b.locus(1));
        assert!(!b.defer(&read(b'b', 2, 8, 127), Some(2)));
        assert_eq!(b.resume().len(), 1);
        assert!(!b.defer(&read(b'c', 3, 2, 30), Some(2)));
        assert!(!b.locus(2));
        assert!(b.defer(&read(b'a', 30, 4, 31), None));
        assert!(b.locus(30));
        b.send(None);
        while !b.jobs.is_empty() {
            b.receive();
        }
        assert_eq!(b.total.depth, [0, 2]);
        assert_eq!(b.total.qualities[30..32], [1, 1]);
    }

    #[test]
    fn edge_tails_keep_quality_order_across_an_unreported_position() {
        let mut batch = Edges {
            first: 10,
            last: 10,
            through: 12,
            emit: vec![true],
            blocks: vec![(10, 0..3), (11, 3..5)],
            bases: [30, 31, 32, 40, 41]
                .map(|quality| Observation {
                    quality,
                    called: true,
                    overlap: false,
                    masked: false,
                })
                .to_vec(),
        };
        let first = batch.split(11).count(20, 1);
        assert_eq!(first.sums.qualities[30], 1);
        assert_eq!(first.sums.depth, [0, 1]);
        batch.last = 12;
        batch.emit = vec![false, true];
        let rest = batch.count(20, 1);
        assert_eq!(rest.sums.qualities[31..33], [1, 1]);
        assert_eq!(rest.sums.qualities[40..42], [0, 0]);
        assert_eq!(rest.sums.high, [0, 1]);
        assert_eq!(rest.sums.capping, 1);
        assert_eq!(rest.depths[0].high, 2);
    }
}
