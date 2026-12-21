//! Port of `picard/sam/markduplicates/MarkDuplicates.java` (owner: T15).

use super::umi_util::UmiUtil;
use super::util::abstract_mark_duplicates_command_line_program::{Options, Programs, caps};
use super::util::library_id_generator::Libraries;
use super::util::optical_duplicate_finder::{self, Progress};
use super::util::read_ends_for_mark_duplicates::{End, Ranges, ReadEnd, size_of};
use super::util::read_ends_for_mark_duplicates_codec::{Codec, Member, MemberCodec};
use crate::helpers::hts_pipeline2::{Codec as SpillCodec, spill};
use crate::helpers::hts_records as hts;
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;
use ruhtsjdk::htsjdk::samtools::util::{SortingCollection, SortingError, SortingLongCollection};
use ruhtsjdk::htsjdk::samtools::{
    CoordinateSortedPairInfoMap, FactorySamReader, GroupOrder, MergingSamRecordIterator,
    PairInfoMapError, SAMFileHeader, SAMRecord, SAMRecordError, SAMTagValue, SamFileHeaderMerger,
    SamMergeError, SamReadIterator, SamReader, SamReaderFactory, SamReaderFactoryOption, SortOrder,
    ValidationStringency,
};
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_jdk::java::lang::j_str::JStr;
use rupicard_spi::{bytes, markdup_sort, runtime};
use std::cell::Cell;
use std::collections::HashMap;
use std::rc::Rc;
use std::sync::Arc;

pub(crate) const CLASS: &str = "picard.sam.markduplicates.MarkDuplicates";

#[derive(Clone, Copy, Debug, Default)]
pub struct MarkDuplicates;

fn s(text: &str) -> Value {
    Value::Str(JavaString::of(text))
}

fn info<T: Transport>(ch: &mut Channel<T>, parts: &[Value]) -> Result<(), Fault> {
    runtime::log(ch, CLASS, runtime::Level::Info, None, parts)?;
    ch.flush()
}

fn memory<T: Transport>(ch: &mut Channel<T>, stage: &str) -> Result<i64, Fault> {
    let m = runtime::memory_after_gc(ch)?;
    info(
        ch,
        &[
            s(stage),
            s(" freeMemory: "),
            Value::Long(m.free),
            s("; totalMemory: "),
            Value::Long(m.total),
            s("; maxMemory: "),
            Value::Long(m.max),
        ],
    )?;
    Ok(m.max)
}

fn error<T: Transport>(ch: &mut Channel<T>, e: SAMRecordError) -> Fault {
    hts::exception(ch, e.className(), e.getMessageOrNull().map(str::to_owned))
}

fn sort_error<T: Transport>(ch: &mut Channel<T>, e: SortingError) -> Fault {
    hts::exception(ch, e.className(), e.getMessage())
}

impl<T: Transport> Program<T> for MarkDuplicates {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = Options::read(clp)?;
        // Launcher preflight already validated the single local input.
        bytes::assert_file_is_writable(clp.ch, &JavaString::of(&opts.output))?;
        bytes::assert_file_is_writable(clp.ch, &JavaString::of(&opts.metrics))?;
        let max = memory(clp.ch, "Start of doWork")?;
        let caps = caps(max)?;
        info(
            clp.ch,
            &[s(
                "Reading input file and constructing read end information.",
            )],
        )?;
        let (ends, mut libraries, mut pg) = build(clp.ch, &opts, &caps, max)?;
        let max = memory(clp.ch, "After buildSortedReadEndLists")?;
        let mut indices = ends.duplicates(clp.ch, &opts, &caps, max, &mut libraries)?;
        memory(clp.ch, "After generateDuplicateIndexes")?;
        info(
            clp.ch,
            &[
                s("Marking "),
                Value::Int(indices.count),
                s(" records as duplicates."),
            ],
        )?;
        info(
            clp.ch,
            &[
                s("Found "),
                Value::Long(libraries.optical_count()),
                s(" optical duplicate clusters."),
            ],
        )?;
        write_bam(clp, &opts, &caps, &mut pg, &mut libraries, &mut indices)?;
        info(clp.ch, &[s("Closed outputs. Getting more Memory Stats.")])?;
        memory(clp.ch, "After output close")?;
        libraries.write(clp, &caps, &opts.metrics)?;
        Ok(0)
    }
}

type EndOrder = Box<dyn Fn(&End, &End) -> i32>;

struct SortedEnds {
    native: SortingCollection<End, Codec, EndOrder>,
    replay: Rc<Cell<bool>>,
    ranges: Ranges,
    limit: i32,
    dirs: Vec<String>,
    barcodes: bool,
    caps: Caps,
    java: Option<markdup_sort::Sort>,
}

fn end_error<T: Transport>(ch: &mut Channel<T>, e: SortingError) -> Fault {
    spill(ch, &e, SpillCodec::ReadEnds).unwrap_or_else(|| sort_error(ch, e))
}

impl SortedEnds {
    fn new(opts: &Options, caps: Caps, limit: i32) -> Result<Self, SortingError> {
        let replay = Rc::new(Cell::new(false));
        let restore = replay.clone();
        let order: EndOrder = Box::new(move |a, b| if restore.get() { 0 } else { a.compare(b) });
        Ok(Self {
            native: SortingCollection::newInstanceFromPaths(Codec, order, limit, &opts.tmp)?,
            replay,
            ranges: Ranges::default(),
            limit,
            dirs: opts.tmp.clone(),
            barcodes: opts.use_barcodes(),
            caps,
            java: None,
        })
    }

    fn add<T: Transport>(&mut self, ch: &mut Channel<T>, end: End) -> Result<(), Fault> {
        if let Some(sort) = &mut self.java {
            return sort.add(ch, end);
        }
        if !self.ranges.overflow(&end) {
            return self.native.add(end).map_err(|e| end_error(ch, e));
        }

        // Before the first risky end, every completed run was safely sorted.
        // With all keys equal RuHTSJDK preserves the unsorted tail and drains
        // the runs in creation order. A stable re-sort leaves each completed
        // run unchanged. The JVM sees the tail in insertion order, at exactly
        // the original limit, and handles even a risk confined to the merge.
        let mut sort =
            markdup_sort::Sort::open(ch, &self.caps, self.barcodes, self.limit, &self.dirs)?;
        self.replay.set(true);
        for row in self.native.iterator().map_err(|e| end_error(ch, e))? {
            let row = row.map_err(|e| sort_error(ch, e))?;
            sort.add(ch, row)?;
        }
        self.native.cleanup();
        sort.add(ch, end)?;
        self.java = Some(sort);
        Ok(())
    }

    fn done<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<(), Fault> {
        if let Some(sort) = &mut self.java {
            sort.done(ch)
        } else {
            self.native.doneAdding().map_err(|e| end_error(ch, e))
        }
    }

    fn drain<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        mut visit: impl FnMut(&mut Channel<T>, End) -> Result<(), Fault>,
    ) -> Result<(), Fault> {
        if let Some(sort) = &mut self.java {
            loop {
                let batch = sort.next(ch)?;
                if batch.is_empty() {
                    break;
                }
                for &end in batch {
                    visit(ch, end)?;
                }
            }
        } else {
            for item in self.native.iterator().map_err(|e| end_error(ch, e))? {
                let end = item.map_err(|e| sort_error(ch, e))?;
                visit(ch, end)?;
            }
        }
        Ok(())
    }

    fn cleanup<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<(), Fault> {
        if let Some(sort) = self.java.take() {
            sort.cleanup(ch)
        } else {
            self.native.cleanup();
            Ok(())
        }
    }
}

struct Ends {
    pairs: SortedEnds,
    fragments: SortedEnds,
}

struct Pending {
    end: End,
    key: Option<String>,
    read_one: bool,
}

// The query-name case uses only keyed lookups. The coordinate case
// keeps one reference in RAM and spills the rest via RuHTSJDK.
enum Mates {
    Query(HashMap<(i32, String), End>),
    Coordinate(Box<CoordinateSortedPairInfoMap<String, End, Codec>>),
}

impl Mates {
    fn pair(&mut self, key: String, end: End) -> Result<Option<End>, PairInfoMapError> {
        match self {
            Self::Query(map) => {
                let mut k = (end.first.0, key);
                let mate = map.remove(&k);
                if mate.is_none() {
                    k.0 = end.second.0;
                    map.insert(k, end);
                }
                Ok(mate)
            }
            Self::Coordinate(map) => {
                let mate = map.remove(end.first.0, &key)?;
                if mate.is_none() {
                    map.put(end.second.0, key, end)?;
                }
                Ok(mate)
            }
        }
    }

    fn counts(&self) -> (i32, i32) {
        match self {
            Self::Query(map) => (map.len() as i32, map.len() as i32),
            Self::Coordinate(map) => (map.size(), map.sizeInRam()),
        }
    }
}

fn map_error<T: Transport>(ch: &mut Channel<T>, e: PairInfoMapError) -> Fault {
    hts::exception(ch, e.className(), e.getMessage().map(str::to_owned))
}

#[derive(Default)]
struct Batch {
    pending: Vec<Pending>,
    bytes: usize,
}

impl Batch {
    fn flush<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        ends: &mut Ends,
        mates: &mut Mates,
    ) -> Result<(), Fault> {
        if self.pending.is_empty() {
            return Ok(());
        }
        self.bytes = 0;
        for record in self.pending.drain(..) {
            ends.add(ch, mates, record)?;
        }
        Ok(())
    }
}

impl Ends {
    fn add<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        mates: &mut Mates,
        record: Pending,
    ) -> Result<(), Fault> {
        let Pending { end, key, read_one } = record;
        self.fragments.add(ch, end)?;
        if let Some(key) = key
            && let Some(mate) = mates.pair(key, end).map_err(|e| map_error(ch, e))?
        {
            self.pairs.add(ch, mate.pair(end, read_one))?;
        }
        Ok(())
    }
}

// openInputs is repeated on both passes. Keep input header identities
// for RG/PG translations. Never merge a single reader (its PGs, comments
// and group order must survive unchanged).
struct Inputs {
    readers: Vec<FactorySamReader<'static>>,
    merger: Option<SamFileHeaderMerger>,
    header: Arc<SAMFileHeader>,
    assume: bool,
}

impl Inputs {
    fn open<T: Transport>(ch: &mut Channel<T>, opts: &Options, eager: bool) -> Result<Self, Fault> {
        let policy = ValidationStringency::valueOf(&opts.common.validation_stringency)
            .map_err(Fault::Internal)?;
        let mut readers = Vec::new();
        let mut headers = Vec::new();
        for path in &opts.inputs {
            let mut factory = SamReaderFactory::makeDefault();
            factory
                .setValidationStringency(policy)
                .setUseAsyncIo(opts.inputs.len() == 1 && hts::threads() > 1);
            if eager {
                factory.enable([SamReaderFactoryOption::EAGERLY_DECODE]);
            }
            let reader = crate::helpers::hts_pipeline2::open_file(ch, &factory, path)?;
            headers.push(
                reader
                    .getSharedFileHeader()
                    .ok_or_else(|| Fault::Internal("missing header".into()))?,
            );
            readers.push(reader);
        }
        let first = headers
            .first()
            .ok_or_else(|| Fault::Internal("missing INPUT".into()))?;
        let (header, merger) = if readers.len() == 1 {
            (first.clone(), None)
        } else {
            let order = opts.assume.unwrap_or_else(|| first.getSortOrder());
            if !matches!(order, SortOrder::coordinate | SortOrder::queryname) {
                return Err(Fault::Internal(
                    "merge order changed after preflight".into(),
                ));
            }
            let merger =
                SamFileHeaderMerger::new(order, headers, false).map_err(|e| merge_error(ch, e))?;
            (merger.sharedHeader(), Some(merger))
        };
        Ok(Self {
            readers,
            merger,
            header,
            assume: opts.assume.is_some(),
        })
    }

    fn records<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<Records<'_>, Fault> {
        match &self.merger {
            None => self.readers[0]
                .iterator()
                .map(|it| Records::Single(Box::new(it)))
                .map_err(|e| hts::read_error(ch, e)),
            Some(merger) => {
                MergingSamRecordIterator::fromReaders(merger, &mut self.readers, self.assume)
                    .map(|it| Records::Merged(Box::new(it)))
                    .map_err(|e| merge_error(ch, e))
            }
        }
    }
}

enum Records<'a> {
    Single(Box<SamReadIterator<'a>>),
    Merged(Box<MergingSamRecordIterator<'a>>),
}

impl Iterator for Records<'_> {
    type Item = Result<SAMRecord, SamMergeError>;
    fn next(&mut self) -> Option<Self::Item> {
        match self {
            Self::Single(it) => it.next().map(|r| r.map_err(Into::into)),
            Self::Merged(it) => it.next(),
        }
    }
}

impl Records<'_> {
    fn close(&mut self) {
        match self {
            Self::Single(it) => it.close(),
            Self::Merged(it) => it.close(),
        }
    }
}

fn merge_error<T: Transport>(ch: &mut Channel<T>, e: SamMergeError) -> Fault {
    match e {
        SamMergeError::Reader(e) => hts::read_error(ch, *e),
        _ => hts::exception(ch, e.className(), e.getMessage()),
    }
}

fn build<T: Transport>(
    ch: &mut Channel<T>,
    opts: &Options,
    caps: &Caps,
    max: i64,
) -> Result<(Ends, Libraries, Programs), Fault> {
    let barcodes = opts.use_barcodes();
    let limit =
        ((max as f64 * opts.ratio / f64::from(size_of(barcodes))) as i32).min(i32::MAX - 32);
    info(
        ch,
        &[
            s("Will retain up to "),
            Value::Int(limit),
            s(" data points before spilling to disk."),
        ],
    )?;
    let mut new_sort = || SortedEnds::new(opts, *caps, limit).map_err(|e| sort_error(ch, e));
    let mut ends = Ends {
        pairs: new_sort()?,
        fragments: new_sort()?,
    };
    let mut inputs = Inputs::open(ch, opts, true)?;
    let header = inputs.header.clone();
    let order = opts.assume.unwrap_or_else(|| header.getSortOrder());
    let query = order == SortOrder::queryname;
    let mut it = inputs.records(ch)?;
    let mut mates = if query {
        Mates::Query(HashMap::new())
    } else {
        Mates::Coordinate(Box::new(
            CoordinateSortedPairInfoMap::new(8000, Codec).map_err(|e| map_error(ch, e))?,
        ))
    };
    let mut progress = hts::Progress::new(ch)?;
    let mut libraries = Libraries::new(&header);
    let mut pg = Programs::default();
    let mut batch = Batch::default();
    let mut warned = false;
    let mut previous = String::new();
    let mut first_index = 0;
    for result in &mut it {
        let rec = result.map_err(|e| merge_error(ch, e))?;
        pg.see(
            rec.getStringAttribute("PG")
                .map_err(|e| error(ch, e.into()))?,
        );
        let name = rec.getReadName().unwrap_or_default();
        if query && name != previous {
            previous.clear();
            previous.push_str(name);
            first_index = progress.count;
        }
        if rec.getReadUnmappedFlag() {
            if rec.getReferenceIndex().map_err(|e| error(ch, e))? == -1
                && order == SortOrder::coordinate
            {
                break;
            }
        } else if !rec.isSecondaryOrSupplementary() {
            let index = if query { first_index } else { progress.count };
            let mut end = End::fragment(&rec, index, opts.scoring).map_err(|e| error(ch, e))?;
            end.library = libraries.id(&rec).map_err(|e| error(ch, e))?;
            let rg = rec
                .getStringAttribute("RG")
                .map_err(|e| error(ch, e.into()))?;
            let groups = header.getReadGroups();
            let rg_index = rg.map_or(0, |id| {
                groups
                    .iter()
                    .position(|g| g.getReadGroupId() == Some(id))
                    .unwrap_or(groups.len())
            });
            optical_duplicate_finder::locate(ch, &mut end, name, rg_index as i16, &mut warned)?;
            let read_one =
                !rec.getReadPairedFlag() || rec.getFirstOfPairFlag().map_err(|e| error(ch, e))?;
            if barcodes {
                let normalized = UmiUtil::getTopStrandNormalizedUmi(
                    Some(&rec),
                    opts.barcodes[0].as_deref(),
                    opts.duplex,
                )
                .map_err(|e| {
                    hts::exception(
                        ch,
                        e.class(),
                        e.getMessage()
                            .map(|s| String::from_utf16_lossy(s.as_units())),
                    )
                })?;
                // MarkDuplicates uses Objects.hash(String) for the template.
                // The per-read tags use String.hashCode directly.
                let hash = |s: &str| JStr::from(s).hashCode();
                end.barcode = [
                    31_i32.wrapping_add(normalized.as_deref().map_or(0, hash)),
                    0,
                    0,
                ];
                batch.bytes += 128 + normalized.as_ref().map_or(0, |s| s.len() * 2);
                let slot = if read_one { 1 } else { 2 };
                if let Some(tag) = opts.barcodes[slot].as_deref()
                    && let Some(text) = rec
                        .getStringAttribute(tag)
                        .map_err(|e| error(ch, e.into()))?
                {
                    end.barcode[slot] = hash(text);
                    batch.bytes += text.len() * 2 + 16;
                }
            }
            let key = if end.paired() {
                let group = rec
                    .getReadGroup()
                    .map_err(|e| error(ch, e))?
                    .and_then(|g| g.getReadGroupId())
                    .ok_or_else(|| {
                        // Observed in the pair-without-read-group case.
                        let message = concat!(
                            "Cannot invoke \"htsjdk.samtools.SAMReadGroupRecord.getReadGroupId()\" ",
                            "because the return value of \"htsjdk.samtools.SAMRecord.getReadGroup()\" is null"
                        );
                        hts::exception(ch, "java.lang.NullPointerException", Some(message.into()))
                    })?;
                Some(format!("{group}{name}"))
            } else {
                None
            };
            let record = Pending { end, key, read_one };
            if barcodes {
                batch.pending.push(record);
                if batch.pending.len() >= caps.records.min(4096) as usize
                    || batch.bytes >= caps.bytes as usize
                {
                    batch.flush(ch, &mut ends, &mut mates)?;
                }
            } else {
                ends.add(ch, &mut mates, record)?;
            }
        }
        if (progress.count + 1) % 1_000_000 == 0 {
            batch.flush(ch, &mut ends, &mut mates)?;
        }
        progress.record(ch, CLASS, "Read", &rec)?;
        if progress.count % 1_000_000 == 0 {
            let (size, ram) = mates.counts();
            info(
                ch,
                &[
                    s("Tracking "),
                    Value::Int(size),
                    s(" as yet unmatched pairs. "),
                    Value::Int(ram),
                    s(" records in RAM."),
                ],
            )?;
        }
    }
    batch.flush(ch, &mut ends, &mut mates)?;
    info(
        ch,
        &[
            s("Read "),
            Value::Long(progress.count),
            s(" records. "),
            Value::Int(mates.counts().0),
            s(" pairs never matched."),
        ],
    )?;
    it.close();
    ends.pairs.done(ch)?;
    ends.fragments.done(ch)?;
    Ok((ends, libraries, pg))
}

type Members = SortingCollection<Member, MemberCodec, fn(&Member, &Member) -> i32>;

struct Indices {
    duplicates: SortingLongCollection,
    optical: Option<SortingLongCollection>,
    members: Option<Members>,
    count: i32,
}

impl Ends {
    fn duplicates<T: Transport>(
        mut self,
        ch: &mut Channel<T>,
        opts: &Options,
        caps: &Caps,
        max: i64,
        libraries: &mut Libraries,
    ) -> Result<Indices, Fault> {
        let overhead = if opts.tag_members {
            16
        } else {
            SortingLongCollection::SIZEOF
        };
        let mut limit =
            (max as f64 * 0.25 / f64::from(overhead)).min(f64::from(i32::MAX - 32)) as i32;
        let optical = if opts.remove_optical || opts.tagging != "DontTag" {
            limit /= (overhead + SortingLongCollection::SIZEOF) / overhead;
            Some(SortingLongCollection::new(limit, &opts.tmp).map_err(|e| sort_error(ch, e))?)
        } else {
            None
        };
        info(
            ch,
            &[
                s("Will retain up to "),
                Value::Int(limit),
                s(" duplicate indices before spilling to disk."),
            ],
        )?;
        let duplicates =
            SortingLongCollection::new(limit, &opts.tmp).map_err(|e| sort_error(ch, e))?;
        let members = if opts.tag_members {
            // Comparator.comparing(read -> read.readIndexInFile) orders the
            // narrowed signed int directly. SortingLongCollection also compares
            // primitive values directly, including at its spill merge.
            Some(
                Members::newInstanceFromPaths(
                    MemberCodec,
                    |a, b| a.index.cmp(&b.index) as i32,
                    limit,
                    &opts.tmp,
                )
                .map_err(|e| sort_error(ch, e))?,
            )
        } else {
            None
        };
        let mut indices = Indices {
            duplicates,
            optical,
            members,
            count: 0,
        };
        let mut group = vec![];
        for (pairs, sort, message) in [
            (
                true,
                &mut self.pairs,
                "Traversing read pair information and detecting duplicates.",
            ),
            (
                false,
                &mut self.fragments,
                "Traversing fragment information and detecting duplicates.",
            ),
        ] {
            info(ch, &[s(message)])?;
            sort.drain(ch, |ch, end| {
                if group
                    .first()
                    .is_some_and(|first| !end.comparable(first, pairs))
                {
                    indices.mark(ch, caps, opts, libraries, &group, pairs)?;
                    group.clear();
                }
                group.push(end);
                Ok(())
            })?;
            if !group.is_empty() {
                indices.mark(ch, caps, opts, libraries, &group, pairs)?;
                group.clear();
            }
            sort.cleanup(ch)?;
        }
        info(ch, &[s("Sorting list of duplicate records.")])?;
        indices
            .duplicates
            .doneAddingStartIteration()
            .map_err(|e| sort_error(ch, e))?;
        if let Some(optical) = &mut indices.optical {
            optical
                .doneAddingStartIteration()
                .map_err(|e| sort_error(ch, e))?;
        }
        if let Some(members) = &mut indices.members {
            members.doneAdding().map_err(|e| sort_error(ch, e))?;
        }
        Ok(indices)
    }
}

impl Indices {
    fn duplicate(&mut self, index: i64) -> Result<(), SortingError> {
        self.duplicates.add(index)?;
        self.count = self.count.wrapping_add(1);
        Ok(())
    }

    fn mark<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        caps: &Caps,
        opts: &Options,
        libraries: &mut Libraries,
        group: &[End],
        pairs: bool,
    ) -> Result<(), Fault> {
        // On tied scores the first sorted end wins, even if all are negative.
        let best = group
            .iter()
            .enumerate()
            .max_by_key(|(i, e)| (e.score, std::cmp::Reverse(*i)))
            .unwrap()
            .0;
        if !pairs {
            let has_pair = group.iter().any(End::paired);
            for (i, e) in group.iter().enumerate() {
                if !e.paired() && (has_pair || i != best) {
                    self.duplicate(e.index).map_err(|e| sort_error(ch, e))?;
                }
            }
            return Ok(());
        }
        if group.len() == 1 {
            libraries.count_set(group[0].library, 1, 0);
            return Ok(());
        }
        let flags = opts.finder.find(ch, caps, group, best)?;
        let size = group.len() as i32;
        libraries.count_set(
            group[0].library,
            size,
            flags.iter().filter(|&&f| f).count() as i32,
        );
        for (i, e) in group.iter().enumerate() {
            let indexes =
                std::iter::once(e.index).chain((e.index != e.mate_index).then_some(e.mate_index));
            for index in indexes {
                if i != best {
                    self.duplicate(index).map_err(|e| sort_error(ch, e))?;
                    if flags[i]
                        && let Some(optical) = &mut self.optical
                    {
                        optical.add(index).map_err(|e| sort_error(ch, e))?;
                    }
                }
                if let Some(members) = &mut self.members {
                    members
                        .add(Member {
                            index: index as i32,
                            representative: group[best].index as i32,
                            size,
                        })
                        .map_err(|e| sort_error(ch, e))?;
                }
            }
        }
        Ok(())
    }
}

struct Cursor<'a> {
    sorted: &'a mut SortingLongCollection,
    next: i64,
}

impl<'a> Cursor<'a> {
    fn new(sorted: &'a mut SortingLongCollection) -> Result<Self, SortingError> {
        let mut cursor = Self {
            sorted,
            next: i64::MAX,
        };
        cursor.advance()?;
        Ok(cursor)
    }
    fn advance(&mut self) -> Result<(), SortingError> {
        self.next = if self.sorted.hasNext()? {
            self.sorted.next()?
        } else {
            i64::MAX
        };
        Ok(())
    }
    fn marked(&mut self, index: i64, same: bool) -> Result<bool, SortingError> {
        if index > self.next && !same {
            self.advance()?;
        }
        Ok(index == self.next || index > self.next && same)
    }
}

fn write_bam<T: Transport>(
    clp: &mut Clp<'_, T>,
    opts: &Options,
    caps: &Caps,
    pg: &mut Programs,
    libraries: &mut Libraries,
    indices: &mut Indices,
) -> Result<(), Fault> {
    let mut inputs = Inputs::open(clp.ch, opts, false)?;
    let header = inputs.header.clone();
    let mut it = inputs.records(clp.ch)?;
    let order = opts.assume.unwrap_or_else(|| header.getSortOrder());
    let query = order == SortOrder::queryname;
    let mut output_header = header
        .tryClone()
        .map_err(|e| hts::exception(clp.ch, e.className(), Some(e.getMessage())))?;
    info(
        clp.ch,
        &[s("Reads are assumed to be ordered by: "), s(order.name())],
    )?;
    if let Some(assume) = opts.assume {
        output_header.setSortOrder(assume);
    }
    if opts.assume == Some(SortOrder::queryname) {
        output_header.setGroupOrder(GroupOrder::query);
        output_header.setSortOrder(SortOrder::unknown);
        info(
            clp.ch,
            &[s(
                "Output will not be re-sorted. Output header will state SO:unknown GO:query",
            )],
        )?;
    }
    if !query && order != SortOrder::coordinate {
        let assume = opts.assume.map_or("null", |v| v.name());
        return Err(picard_exception(
            clp.ch,
            &JavaString::of(&format!(
                "This program requires input that are either coordinate or query sorted (according to the header, or at least ASSUME_SORT_ORDER and the content.) Found ASSUME_SORT_ORDER={assume} and header sortorder={order}"
            )),
        ));
    }
    pg.chain(clp, caps, &mut output_header)?;
    let ch = &mut *clp.ch;
    let mut writer = hts::writer_with_header(ch, output_header.into(), &opts.output, &opts.common)?;
    let body = writer.pipeline(ch, &opts.output, &opts.common, |ch, writer| {
        let mut optical = indices
            .optical
            .as_mut()
            .map(Cursor::new)
            .transpose()
            .map_err(|e| sort_error(ch, e))?;
        let mut duplicates = Cursor::new(&mut indices.duplicates).map_err(|e| sort_error(ch, e))?;
        let mut members = indices
            .members
            .as_mut()
            .map(|m| m.iterator())
            .transpose()
            .map_err(|e| sort_error(ch, e))?;
        let mut member = members
            .as_mut()
            .and_then(Iterator::next)
            .transpose()
            .map_err(|e| sort_error(ch, e))?;
        let mut progress = Progress::new(ch, 10_000_000, "Written", "records", true)?;
        let mut duplicate_name = None;
        let mut member_name = None;
        let mut last = (String::new(), 0);
        let mut backwards = 0;
        for (index, item) in (0i64..).zip(&mut it) {
            let mut rec = item.map_err(|e| merge_error(ch, e))?;
            let name = rec.getReadName();
            let same = query && name == duplicate_name.as_deref();
            let duplicate = duplicates
                .marked(index, same)
                .map_err(|e| sort_error(ch, e))?;
            libraries
                .record(&rec, duplicate)
                .map_err(|e| error(ch, e))?;
            let sequencing = optical
                .as_mut()
                .map(|c| c.marked(index, same))
                .transpose()
                .map_err(|e| sort_error(ch, e))?
                .unwrap_or(false);
            let same_member = query && name == member_name.as_deref();
            if let Some(m) = member
                && index > i64::from(m.index)
                && !same_member
                && let Some(next) = members.as_mut().and_then(Iterator::next)
            {
                member = Some(next.map_err(|e| sort_error(ch, e))?);
            }
            let tag = member.filter(|m| {
                (index == i64::from(m.index) || (same_member && index > i64::from(m.index)))
                    && !rec.isSecondaryOrSupplementary()
                    && !rec.getReadUnmappedFlag()
            });
            if tag.is_some() && query {
                member_name = name.map(str::to_owned);
            }
            if duplicate && query {
                duplicate_name = name.map(str::to_owned);
            }
            rec.setDuplicateReadFlag(duplicate);
            annotate(&mut rec, opts, duplicate, sequencing, tag).map_err(|e| error(ch, e))?;
            if duplicate && opts.remove || sequencing && opts.remove_optical {
                continue;
            }
            if opts.add_pg {
                let new = pg.get(
                    rec.getStringAttribute("PG")
                        .map_err(|e| error(ch, e.into()))?,
                );
                rec.setAttribute("PG", new.map(SAMTagValue::String))
                    .map_err(|e| error(ch, e.into()))?;
            }
            let chrom = rec.getReferenceName();
            if last.0 != chrom {
                last.0.clear();
                last.0.push_str(chrom);
            } else if chrom != "*" && rec.getAlignmentStart() < last.1 {
                backwards += 1;
            }
            last.1 = rec.getAlignmentStart();
            let report_name = if backwards > 1000 {
                rec.getReadName().map(str::to_owned)
            } else {
                None
            };
            writer.add_owned(ch, rec, &opts.output)?;
            if progress.tick(ch)? {
                writer.sync(ch, &opts.output)?;
                progress.report(ch, CLASS, &last.0, last.1, report_name.as_deref())?;
            }
        }
        writer.sync(ch, &opts.output)?;
        info(ch, &[s("Writing complete. Closing input iterator.")])?;
        it.close();
        info(ch, &[s("Duplicate Index cleanup.")])?;
        indices.duplicates.cleanup();
        drop(members);
        if let Some(collection) = &mut indices.members {
            info(ch, &[s("Representative read Index cleanup.")])?;
            collection.cleanup();
        }
        info(ch, &[s("Getting Memory Stats.")])?;
        memory(ch, "Before output close")?;
        Ok(())
    });
    // try-with-resources also finalizes a partial BAM on an iteration error.
    let close = writer.close(ch, &opts.output);
    if let (Err(Fault::Thrown(primary)), Err(Fault::Thrown(secondary))) = (&body, &close) {
        runtime::token_suppress(ch, primary.id, secondary.id)?;
    }
    body.and(close)
}

fn annotate(
    rec: &mut SAMRecord,
    opts: &Options,
    duplicate: bool,
    sequencing: bool,
    member: Option<Member>,
) -> Result<(), SAMRecordError> {
    if opts.clear_dt {
        rec.setAttribute("DT", None)?;
    }
    if duplicate && opts.tagging != "DontTag" && (sequencing || opts.tagging == "All") {
        let code = if sequencing { "SQ" } else { "LB" };
        rec.setAttribute("DT", SAMTagValue::String(code.to_owned()))?;
    }
    if let Some(m) = member {
        rec.setAttribute("DI", SAMTagValue::Integer(m.representative))?;
        rec.setAttribute("DS", SAMTagValue::Integer(m.size))?;
    }
    Ok(())
}
