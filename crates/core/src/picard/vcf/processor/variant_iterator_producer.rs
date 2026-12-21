//! Port of `picard/vcf/processor/VariantIteratorProducer.java` (owner: T27).

#![allow(non_snake_case)]

use super::{
    super::vcf_format_converter::open_variant_reader,
    util::predicate_filter_decorating_closable_iterator::{
        CloseableSource, FilterError, PredicateFilterDecoratingClosableIterator,
    },
    vcf_file_segment::file_path,
    vcf_path_segment::VcfPathSegment,
    vcf_path_segment_generator::VcfPathSegmentGenerator,
};
use crate::picard::cmdline::command_line_program::{NativeResult, local_path};
use ruhtsjdk::htsjdk::{
    io::HtsPath,
    samtools::util::{Interval, IntervalList, OverlapDetector},
    tribble::{CloseableTribbleIterator, TribbleException},
    variant::{
        variantcontext::VariantContext,
        vcf::{VCFCodecError, VCFFileReader, VCFReader},
    },
};
use std::{
    collections::HashMap,
    error::Error,
    fmt::Write,
    ops::Range,
    path::{Path, PathBuf},
    sync::{Arc, Mutex},
};

pub const ONE_HUNDRED_MILLION: i64 = 100_000_000;

/// Java File.toURI() preserves dot components and uses an empty authority.
pub(super) fn file_uri(path: &Path) -> NativeResult<String> {
    let path = std::env::current_dir()?.join(file_path(path));
    let mut uri = String::from("file:");
    for ch in path.to_string_lossy().chars() {
        if ch.is_ascii_alphanumeric()
            || "-_.!~*'();/:@&=+$,".contains(ch)
            || (!ch.is_ascii() && !ch.is_control() && !ch.is_whitespace())
        {
            uri.push(ch);
        } else {
            for byte in ch.encode_utf8(&mut [0; 4]).bytes() {
                write!(uri, "%{byte:02X}")?;
            }
        }
    }
    if path.is_dir() && !uri.ends_with('/') {
        uri.push('/');
    }
    Ok(uri)
}

fn file_paths(vcfs: Vec<PathBuf>) -> NativeResult<Vec<String>> {
    vcfs.iter().map(|p| file_uri(p)).collect()
}

pub trait VariantIteratorProducer {
    fn iterators(&self) -> Range<usize>;
    fn close(&self) -> NativeResult<()>;

    fn byHundredMegabaseChunksWithOnTheFlyFilteringByInterval(
        vcfs: Vec<PathBuf>,
        intervals: &IntervalList,
    ) -> NativeResult<Threadsafe>
    where
        Self: Sized,
    {
        Self::byHundredMegabasePathChunksWithOnTheFlyFilteringByInterval(
            file_paths(vcfs)?,
            intervals,
        )
    }

    fn byHundredMegabasePathChunksWithOnTheFlyFilteringByInterval(
        vcfs: Vec<String>,
        intervals: &IntervalList,
    ) -> NativeResult<Threadsafe>
    where
        Self: Sized,
    {
        Threadsafe::withIntervals(
            VcfPathSegmentGenerator::byWholeContigSubdividingWithWidth(ONE_HUNDRED_MILLION),
            vcfs,
            Some(intervals),
        )
    }

    fn byHundredMegabaseChunks(vcfs: Vec<PathBuf>) -> NativeResult<Threadsafe>
    where
        Self: Sized,
    {
        Self::byHundredMegabasePathChunks(file_paths(vcfs)?)
    }

    fn byHundredMegabasePathChunks(vcfs: Vec<String>) -> NativeResult<Threadsafe>
    where
        Self: Sized,
    {
        Threadsafe::new(
            VcfPathSegmentGenerator::byWholeContigSubdividingWithWidth(ONE_HUNDRED_MILLION),
            vcfs,
        )
    }
}

#[derive(Debug)]
struct Span {
    start: i32,
    stop: i32,
    index: usize,
}

/// Both unique intervals and validated segments are disjoint. Keeping them
/// ordered by start also orders their ends, so two binary searches suffice.
#[derive(Debug, Default)]
struct Regions(HashMap<String, Vec<Span>>);

impl Regions {
    fn overlapping(&self, contig: &str, start: i32, stop: i32) -> &[Span] {
        let Some(spans) = self.0.get(contig) else {
            return &[];
        };
        if start > stop {
            return &[];
        }
        let first = spans.partition_point(|s| s.stop < start);
        let last = spans.partition_point(|s| s.start <= stop);
        &spans[first..last]
    }

    fn insert(&mut self, interval: &Interval, index: usize) {
        let (start, stop) = (interval.getStart(), interval.getEnd());
        if start > stop {
            return;
        }
        let Some(contig) = interval.getContig() else {
            return;
        };
        let spans = self.0.entry(contig.to_owned()).or_default();
        let pos = spans.partition_point(|s| s.start < start);
        spans.insert(pos, Span { start, stop, index });
    }
}

// Each query and its parent reader must remain on the worker that opened
// them. Only geometry and any deferred reader close error cross threads.
type CloseFailure = Arc<Mutex<Option<String>>>;

#[derive(Debug)]
pub struct Threadsafe {
    segments: Vec<VcfPathSegment>,
    segment_files: Vec<usize>,
    per_file: Vec<Regions>,
    intervals: Option<Regions>,
    close_failure: CloseFailure,
}

impl Threadsafe {
    pub fn new(
        segmenter: impl Into<VcfPathSegmentGenerator>,
        vcfs: Vec<String>,
    ) -> NativeResult<Self> {
        Self::withIntervals(segmenter, vcfs, None)
    }

    pub fn withIntervals(
        segmenter: impl Into<VcfPathSegmentGenerator>,
        vcfs: Vec<String>,
        intervals: Option<&IntervalList>,
    ) -> NativeResult<Self> {
        let mut segmenter = segmenter.into();
        let intervals = if let Some(list) = intervals {
            let unique = list.uniquedWithNames(false)?;
            let values = unique.getIntervals();
            let detector = OverlapDetector::create(values)?;
            segmenter = VcfPathSegmentGenerator::excludingNonOverlaps(segmenter, detector);
            let mut regions = Regions::default();
            for (index, interval) in values.iter().enumerate() {
                regions.insert(interval, index);
            }
            Some(regions)
        } else {
            None
        };

        // Resolve all inputs before checking for conflicts, as in Picard.
        let mut segments = Vec::new();
        for vcf in vcfs {
            for segment in segmenter.forVcf(vcf)? {
                segments.push(segment?);
            }
        }
        let mut per_file = Vec::<Regions>::new();
        let mut segment_files = Vec::with_capacity(segments.len());
        // HtsPath equality and hashing use the immutable URI key. The flag
        // used to report a path-provider error does not take part in either.
        #[allow(clippy::mutable_key_type)]
        let mut file_ids = HashMap::<HtsPath, usize>::new();
        for (index, segment) in segments.iter().enumerate() {
            let interval = segment.correspondingInterval()?;
            let path = HtsPath::new(segment.vcf())?;
            let file = *file_ids.entry(path).or_insert_with(|| {
                per_file.push(Regions::default());
                per_file.len() - 1
            });
            let contig = interval
                .getContig()
                .ok_or("java.lang.NullPointerException")?;
            let conflicts =
                per_file[file].overlapping(contig, interval.getStart(), interval.getEnd());
            if !conflicts.is_empty() {
                let names = conflicts
                    .iter()
                    .map(|s| segments[s.index].toString())
                    .collect::<NativeResult<Vec<_>>>()?;
                return Err(format!("java.lang.IllegalArgumentException: Provided segmenting strategy produced overlapping intervals; {} overlaps with: {}",segment.toString()?,names.join(", ")).into());
            }
            per_file[file].insert(&interval, index);
            segment_files.push(file);
        }
        Ok(Self {
            segments,
            segment_files,
            per_file,
            intervals,
            close_failure: CloseFailure::default(),
        })
    }

    pub fn segments(&self) -> &[VcfPathSegment] {
        &self.segments
    }

    pub fn iteratorForSegment<'a>(
        &'a self,
        readers: &'a mut Readers,
        index: usize,
    ) -> NativeResult<SegmentIterator<'a>> {
        let segment = self.segments.get(index).ok_or_else(|| {
            format!(
                "java.lang.IndexOutOfBoundsException: Index {index} out of bounds for length {}",
                self.segments.len()
            )
        })?;
        let reader = readers.get(&self.close_failure, segment.vcf())?;
        let contig = segment.contig().ok_or("java.lang.NullPointerException")?;
        let cursor = reader
            .query(contig, segment.start(), segment.stop()?)
            .map_err(|error| decode_query_error(segment.vcf(), error))?;
        let mut filters: Vec<Predicate<'a>> = Vec::with_capacity(2);
        if let Some(intervals) = &self.intervals {
            let overlap = OverlapsPredicate { intervals };
            filters.push(Box::new(move |vc| Ok(overlap.apply(vc))));
        }
        let unique = NonUniqueVariantPredicate::new(self, index);
        filters.push(Box::new(move |vc| Ok(unique.apply(vc))));
        let source = QuerySource {
            input: segment.vcf(),
            cursor,
            closed: false,
        };
        let inner = PredicateFilterDecoratingClosableIterator::new(source, filters)
            .map_err(filter_error)?;
        Ok(SegmentIterator { inner })
    }
}

impl VariantIteratorProducer for Threadsafe {
    fn iterators(&self) -> Range<usize> {
        0..self.segments.len()
    }

    fn close(&self) -> NativeResult<()> {
        // Readers are released by their workers before the coordinator joins.
        // Report any close error left by a worker that exited through Drop.
        let failure = self
            .close_failure
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .take();
        if let Some(message) = failure {
            return Err(message.into());
        }
        Ok(())
    }
}

struct NonUniqueVariantPredicate<'a> {
    segments: &'a Regions,
    source_index: usize,
}

impl<'a> NonUniqueVariantPredicate<'a> {
    fn new(producer: &'a Threadsafe, source_index: usize) -> Self {
        Self {
            segments: &producer.per_file[producer.segment_files[source_index]],
            source_index,
        }
    }

    fn apply(&self, vc: &VariantContext) -> bool {
        if vc.getStart() == vc.getEnd() {
            return true;
        }
        let hits = self
            .segments
            .overlapping(vc.getContig(), vc.getStart(), vc.getEnd());
        hits.len() < 2 || !hits.iter().any(|s| s.index < self.source_index)
    }
}

struct OverlapsPredicate<'a> {
    intervals: &'a Regions,
}
impl OverlapsPredicate<'_> {
    fn apply(&self, vc: &VariantContext) -> bool {
        !self
            .intervals
            .overlapping(vc.getContig(), vc.getStart(), vc.getEnd())
            .is_empty()
    }
}

#[derive(Default)]
pub struct Readers {
    open: HashMap<String, VCFFileReader>,
    owner: Option<CloseFailure>,
}

impl Readers {
    fn get(&mut self, owner: &CloseFailure, vcf: &str) -> NativeResult<&mut VCFFileReader> {
        if self
            .owner
            .as_ref()
            .is_some_and(|prior| !Arc::ptr_eq(prior, owner))
        {
            self.close()?;
        }
        self.owner.get_or_insert_with(|| Arc::clone(owner));
        if !self.open.contains_key(vcf) {
            let reader = open_variant_reader(local_path(vcf)?, true)?;
            self.open.insert(vcf.to_owned(), reader);
        }
        Ok(self.open.get_mut(vcf).expect("opened reader"))
    }

    pub fn close(&mut self) -> NativeResult<()> {
        let mut first = None;
        for (_, mut reader) in self.open.drain() {
            if let Err(error) = reader.close() {
                first.get_or_insert(error);
            }
        }
        self.owner = None;
        if let Some(error) = first {
            return Err(query_error(error));
        }
        Ok(())
    }
}

impl Drop for Readers {
    fn drop(&mut self) {
        let owner = self.owner.take();
        if let Err(error) = self.close()
            && let Some(owner) = owner
        {
            owner
                .lock()
                .unwrap_or_else(|e| e.into_inner())
                .get_or_insert_with(|| error.to_string());
        }
    }
}

fn query_error(error: std::io::Error) -> Box<dyn Error> {
    if let Some(cause) = error
        .get_ref()
        .and_then(|e| e.downcast_ref::<TribbleException>())
    {
        return cause.toString().into();
    }
    error.into()
}

// The pinned reader can wrap a VCFCodecError in a RuntimeIOException on
// lookahead. Java reports the malformed record and its source. Keep unrelated I/O
// failures on the original path.
fn decode_query_error(input: &str, error: std::io::Error) -> Box<dyn Error> {
    let mut current: &(dyn Error + 'static) = &error;
    loop {
        if let Some(codec) = current.downcast_ref::<VCFCodecError>()
            && (codec.className() == "htsjdk.tribble.TribbleException"
                || codec
                    .className()
                    .starts_with("htsjdk.tribble.TribbleException$"))
            && let Some(message) = codec.getMessage()
        {
            let source = query_uri(input).unwrap_or_else(|_| input.to_owned());
            return format!(
                "{}: {message}, for input source: {source}",
                codec.className()
            )
            .into();
        }
        let Some(cause) = current
            .downcast_ref::<std::io::Error>()
            .and_then(|e| e.get_ref().map(|e| e as &(dyn Error + 'static)))
            .or_else(|| current.source())
        else {
            break;
        };
        current = cause;
    }
    query_error(error)
}

// VCFFileReader uses the ASCII URI produced by Path.toUri().
fn query_uri(input: &str) -> NativeResult<String> {
    let p = std::path::absolute(local_path(input)?)?;
    let mut uri = String::from("file://");
    for &b in p.as_os_str().as_encoded_bytes() {
        if b.is_ascii_alphanumeric() || b"-_.!~*'();/:@&=+$,".contains(&b) {
            uri.push(char::from(b));
        } else {
            write!(uri, "%{b:02X}")?;
        }
    }
    Ok(uri)
}

struct QuerySource<'a> {
    input: &'a str,
    cursor: Box<dyn CloseableTribbleIterator<VariantContext> + 'a>,
    closed: bool,
}

impl CloseableSource for QuerySource<'_> {
    type Item = VariantContext;
    type Error = Box<dyn Error>;
    fn hasNext(&mut self) -> NativeResult<bool> {
        Ok(self.cursor.hasNext())
    }
    fn next(&mut self) -> NativeResult<VariantContext> {
        self.cursor
            .next()
            .ok_or("java.util.NoSuchElementException")?
            .map_err(|error| decode_query_error(self.input, error))
    }
    fn remove(&mut self) -> NativeResult<()> {
        self.cursor
            .remove()
            .map_err(|error| format!("{}: {error}", error.className()).into())
    }
    fn close(&mut self) -> NativeResult<()> {
        if !self.closed {
            self.cursor.close();
            self.closed = true;
        }
        Ok(())
    }
}

impl Drop for QuerySource<'_> {
    fn drop(&mut self) {
        if !self.closed {
            self.cursor.close();
        }
    }
}

type Predicate<'a> = Box<dyn FnMut(&VariantContext) -> NativeResult<bool> + 'a>;
fn filter_error(error: FilterError<Box<dyn Error>>) -> Box<dyn Error> {
    match error {
        FilterError::Source(cause) => cause,
        other => other.to_string().into(),
    }
}

pub struct SegmentIterator<'a> {
    inner: PredicateFilterDecoratingClosableIterator<QuerySource<'a>, Predicate<'a>>,
}

impl SegmentIterator<'_> {
    pub fn hasNext(&mut self) -> NativeResult<bool> {
        self.inner.hasNext().map_err(filter_error)
    }
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> NativeResult<VariantContext> {
        self.inner.next().map_err(filter_error)
    }
    pub fn close(&mut self) -> NativeResult<()> {
        self.inner.close().map_err(filter_error)
    }
    pub fn remove(&mut self) -> NativeResult<()> {
        self.inner.remove().map_err(filter_error)
    }
}
