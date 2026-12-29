//! Port of `picard/vcf/processor/VcfFileSegmentGenerator.java` (owner: T27).

#![allow(non_snake_case)]

use super::super::vcf_format_converter::open_variant_reader;
use super::vcf_file_segment::VcfFileSegment;
use crate::helpers::{exceptions, lifecycle};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use ruhtsjdk::htsjdk::samtools::{
    SAMSequenceRecord,
    util::{Interval, OverlapDetector},
};
use ruhtsjdk::htsjdk::{tribble::TribbleException, variant::vcf::VCFReader};
use std::{hash::Hash, path::Path, rc::Rc, sync::Arc};

pub type Segments = Box<dyn Iterator<Item = NativeResult<VcfFileSegment>>>;

pub enum VcfFileSegmentGenerator {
    Whole(ByWholeContig),
    Limited(WidthLimitingDecorator),
    Filtered(OverlapFilter),
}

impl VcfFileSegmentGenerator {
    pub fn forVcf(&self, vcf: impl AsRef<Path>) -> NativeResult<Segments> {
        match self {
            Self::Whole(strategy) => strategy.forVcf(vcf),
            Self::Limited(strategy) => strategy.forVcf(vcf),
            Self::Filtered(strategy) => strategy.forVcf(vcf),
        }
    }

    pub fn byWholeContigSubdividingWithWidth(segment_width: i64) -> Self {
        Self::Limited(WidthLimitingDecorator::wrapping(
            ByWholeContig::getInstance(),
            segment_width,
        ))
    }

    pub fn excludingNonOverlaps<T: Clone + Eq + Hash + 'static>(
        strategy: impl Into<Self>,
        overlaps: OverlapDetector<T>,
    ) -> Self {
        Self::Filtered(OverlapFilter {
            strategy: Box::new(strategy.into()),
            keep: Rc::new(move |interval| !overlaps.getOverlaps(interval).is_empty()),
        })
    }
}

pub struct OverlapFilter {
    strategy: Box<VcfFileSegmentGenerator>,
    keep: Rc<dyn Fn(&Interval) -> bool>,
}

impl OverlapFilter {
    pub fn forVcf(&self, vcf: impl AsRef<Path>) -> NativeResult<Segments> {
        // Picard collects the filtered result before returning it. A
        // failure while evaluating an interval must surface in forVcf.
        let mut selected = Vec::new();
        for item in self.strategy.forVcf(vcf)? {
            let segment = item?;
            let interval = segment.correspondingInterval()?;
            if (self.keep)(&interval) {
                selected.push(segment);
            } else {
                lifecycle::log("VcfFileSegmentGenerator").debugLazy(|| {
                    format!(
                        "Ignoring segment because it does not overlap with detector, {}::{}:{}-{}",
                        segment.vcf().file_name().unwrap_or_default().display(),
                        segment.contig().unwrap_or("null"),
                        interval.getStart(),
                        interval.getEnd()
                    )
                });
            }
        }
        Ok(Box::new(selected.into_iter().map(Ok)))
    }
}

#[derive(Clone, Copy, Default)]
pub struct ByWholeContig;

impl ByWholeContig {
    pub const fn new() -> Self {
        Self
    }

    pub fn getInstance() -> &'static Self {
        static INSTANCE: ByWholeContig = ByWholeContig::new();
        &INSTANCE
    }

    pub fn forVcf(&self, vcf: impl AsRef<Path>) -> NativeResult<Segments> {
        let vcf = IOUtil::filePath(vcf.as_ref());
        let sequences = Self::readSequences(&vcf)?;
        Ok(Box::new(sequences.into_iter().map(move |sequence| {
            Ok(VcfFileSegment::ofWholeSequence(sequence, &vcf))
        })))
    }

    pub fn readSequences(vcf: &Path) -> NativeResult<Vec<SAMSequenceRecord>> {
        let mut reader = open_variant_reader(vcf, true).map_err(|error| {
            if let Some(tribble) = error
                .downcast_ref::<std::io::Error>()
                .and_then(|e| e.get_ref())
                .and_then(|e| e.downcast_ref::<TribbleException>())
            {
                return Box::<dyn std::error::Error>::from(tribble.toString());
            }
            error
        })?;
        let dictionary = reader.getFileHeader().getSequenceDictionary()?;
        reader.close()?;
        let dictionary = dictionary.ok_or_else(|| exceptions::error("java.lang.NullPointerException", "Cannot invoke \"htsjdk.samtools.SAMSequenceDictionary.getSequences()\" because \"dict\" is null"))?;
        Ok(dictionary.getSequences().to_vec())
    }
}

impl From<ByWholeContig> for VcfFileSegmentGenerator {
    fn from(strategy: ByWholeContig) -> Self {
        Self::Whole(strategy)
    }
}

impl From<&ByWholeContig> for VcfFileSegmentGenerator {
    fn from(strategy: &ByWholeContig) -> Self {
        Self::Whole(*strategy)
    }
}

pub struct WidthLimitingDecorator {
    underlying: Box<VcfFileSegmentGenerator>,
    width: i64,
}

impl WidthLimitingDecorator {
    pub fn wrapping(basis: impl Into<VcfFileSegmentGenerator>, maximum_width: i64) -> Self {
        Self::new(basis, maximum_width)
    }

    pub fn new(underlying: impl Into<VcfFileSegmentGenerator>, maximum_width: i64) -> Self {
        Self {
            underlying: Box::new(underlying.into()),
            width: maximum_width.wrapping_sub(1),
        }
    }

    pub fn forVcf(&self, vcf: impl AsRef<Path>) -> NativeResult<Segments> {
        let mut segments = Vec::new();
        for basis in self.underlying.forVcf(vcf)? {
            let chunks = VcfFileSegmentSubdivider::new(basis?, self.width.wrapping_add(1));
            let mut it = chunks.iterator();
            let first = it.next_start;
            while it.hasNext()? {
                segments.push(it.next());
                // The wrapped Java cursor may cycle forever. An outer
                // list cannot be returned in that case. Retain the raw
                // cursor behavior for direct subdivision callers.
                if it.next_start == first {
                    return Err("Subdivision repeats without reaching the end of the contig".into());
                }
            }
        }
        Ok(Box::new(segments.into_iter().map(Ok)))
    }
}

impl From<WidthLimitingDecorator> for VcfFileSegmentGenerator {
    fn from(strategy: WidthLimitingDecorator) -> Self {
        Self::Limited(strategy)
    }
}

pub struct VcfFileSegmentSubdivider {
    basis: Arc<VcfFileSegment>,
    width: i64,
}

impl VcfFileSegmentSubdivider {
    pub fn new(basis: VcfFileSegment, maximum_width: i64) -> Self {
        Self {
            basis: Arc::new(basis),
            width: maximum_width.wrapping_sub(1),
        }
    }

    pub fn iterator(&self) -> SubdivisionIterator {
        SubdivisionIterator {
            basis: Arc::clone(&self.basis),
            width: self.width,
            next_start: self.basis.start(),
        }
    }
}

pub struct SubdivisionIterator {
    basis: Arc<VcfFileSegment>,
    width: i64,
    next_start: i32,
}

impl SubdivisionIterator {
    pub fn hasNext(&self) -> NativeResult<bool> {
        Ok(self.next_start <= self.basis.stop()?)
    }

    // Picard does not check hasNext() here. Direct callers can obtain a
    // segment past the end, with the cast still deferred until stop().
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> VcfFileSegment {
        let start = self.next_start;
        self.next_start = start.wrapping_add(self.width.wrapping_add(1) as i32);
        VcfFileSegment::Part(SubSegment {
            basis: Arc::clone(&self.basis),
            width: self.width,
            start,
        })
    }

    pub fn remove(&mut self) -> NativeResult<()> {
        Err(exceptions::without_message("java.lang.UnsupportedOperationException").into())
    }
}

#[derive(Clone, Debug)]
pub struct SubSegment {
    basis: Arc<VcfFileSegment>,
    start: i32,
    width: i64,
}

impl SubSegment {
    pub fn start(&self) -> i32 {
        self.start
    }

    pub fn stop(&self) -> NativeResult<i32> {
        let end = i64::from(self.start)
            .wrapping_add(self.width)
            .min(i64::from(self.basis.stop()?));
        i32::try_from(end).map_err(|_| {
            exceptions::error(
                "java.lang.IllegalArgumentException",
                format!("Out of range: {end}"),
            )
            .into()
        })
    }

    pub fn contig(&self) -> Option<&str> {
        self.basis.contig()
    }

    pub fn vcf(&self) -> &Path {
        self.basis.vcf()
    }
}
