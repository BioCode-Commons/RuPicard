//! Port of `picard/vcf/processor/VcfPathSegmentGenerator.java` (owner: T27).

#![allow(non_snake_case)]

use super::vcf_path_segment::VcfPathSegment;
use crate::helpers::{exceptions, lifecycle};
use crate::picard::cmdline::command_line_program::NativeResult;
use crate::picard::cmdline::command_line_program::{is_file_uri, local_path};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use ruhtsjdk::htsjdk::samtools::{
    SAMSequenceRecord,
    util::{Interval, OverlapDetector},
};
use std::{hash::Hash, path::Path, rc::Rc, sync::Arc};

pub type Segments = Box<dyn Iterator<Item = NativeResult<VcfPathSegment>>>;

pub enum VcfPathSegmentGenerator {
    Whole(ByWholeContig),
    Limited(WidthLimitingDecorator),
    Filtered(OverlapFilter),
}

impl VcfPathSegmentGenerator {
    pub fn forVcf(&self, vcf: impl AsRef<str>) -> NativeResult<Segments> {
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
    strategy: Box<VcfPathSegmentGenerator>,
    keep: Rc<dyn Fn(&Interval) -> bool>,
}

impl OverlapFilter {
    pub fn forVcf(&self, vcf: impl AsRef<str>) -> NativeResult<Segments> {
        // Picard collects the filtered result before returning it. A
        // failure while evaluating an interval must surface in forVcf.
        let mut selected = Vec::new();
        for item in self.strategy.forVcf(vcf)? {
            let segment = item?;
            let interval = segment.correspondingInterval()?;
            if (self.keep)(&interval) {
                selected.push(segment);
            } else {
                lifecycle::log("VcfPathSegmentGenerator").debugLazy(|| {
                    format!(
                        "Ignoring segment because it does not overlap with detector, {}::{}:{}-{}",
                        segment.vcf(),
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

    pub fn forVcf(&self, vcf: impl AsRef<str>) -> NativeResult<Segments> {
        let vcf = vcf.as_ref().to_owned();
        // PicardHtsPath displays the original spelling even for a file URI.
        let path = if is_file_uri(&vcf) || !vcf.contains(':') {
            local_path(&vcf)?
        } else {
            let spec = HtsPath::new(&vcf)?;
            spec.toPath()?.to_owned()
        };
        let sequences = Self::readSequences(&path)?;
        Ok(Box::new(sequences.into_iter().map(move |sequence| {
            Ok(VcfPathSegment::ofWholeSequence(sequence, &vcf))
        })))
    }

    pub fn readSequences(vcf: &Path) -> NativeResult<Vec<SAMSequenceRecord>> {
        super::vcf_file_segment_generator::ByWholeContig::readSequences(vcf)
    }
}

impl From<ByWholeContig> for VcfPathSegmentGenerator {
    fn from(strategy: ByWholeContig) -> Self {
        Self::Whole(strategy)
    }
}

impl From<&ByWholeContig> for VcfPathSegmentGenerator {
    fn from(strategy: &ByWholeContig) -> Self {
        Self::Whole(*strategy)
    }
}

pub struct WidthLimitingDecorator {
    underlying: Box<VcfPathSegmentGenerator>,
    width: i64,
}

impl WidthLimitingDecorator {
    pub fn wrapping(basis: impl Into<VcfPathSegmentGenerator>, maximum_width: i64) -> Self {
        Self::new(basis, maximum_width)
    }

    pub fn new(underlying: impl Into<VcfPathSegmentGenerator>, maximum_width: i64) -> Self {
        Self {
            underlying: Box::new(underlying.into()),
            width: maximum_width.wrapping_sub(1),
        }
    }

    pub fn forVcf(&self, vcf: impl AsRef<str>) -> NativeResult<Segments> {
        let mut segments = Vec::new();
        for basis in self.underlying.forVcf(vcf)? {
            let chunks = VcfPathSegmentSubdivider::new(basis?, self.width.wrapping_add(1));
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

impl From<WidthLimitingDecorator> for VcfPathSegmentGenerator {
    fn from(strategy: WidthLimitingDecorator) -> Self {
        Self::Limited(strategy)
    }
}

pub struct VcfPathSegmentSubdivider {
    basis: Arc<VcfPathSegment>,
    width: i64,
}

impl VcfPathSegmentSubdivider {
    pub fn new(basis: VcfPathSegment, maximum_width: i64) -> Self {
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
    basis: Arc<VcfPathSegment>,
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
    pub fn next(&mut self) -> VcfPathSegment {
        let start = self.next_start;
        self.next_start = start.wrapping_add(self.width.wrapping_add(1) as i32);
        VcfPathSegment::Part(SubSegment {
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
    basis: Arc<VcfPathSegment>,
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

    pub fn vcf(&self) -> &str {
        self.basis.vcf()
    }
}
