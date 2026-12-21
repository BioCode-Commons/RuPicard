//! Port of `picard/vcf/processor/VcfPathSegment.java` (owner: T27).

#![allow(non_snake_case)]

use super::vcf_path_segment_generator::SubSegment;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{SAMSequenceRecord, util::Interval};
use std::sync::Arc;

#[derive(Clone, Debug)]
pub enum VcfPathSegment {
    Whole(Arc<SequenceSizedChunk>),
    Part(SubSegment),
}

impl VcfPathSegment {
    pub fn start(&self) -> i32 {
        match self {
            Self::Whole(chunk) => chunk.start(),
            Self::Part(segment) => segment.start(),
        }
    }

    pub fn stop(&self) -> NativeResult<i32> {
        match self {
            Self::Whole(chunk) => Ok(chunk.stop()),
            Self::Part(segment) => segment.stop(),
        }
    }

    pub fn contig(&self) -> Option<&str> {
        match self {
            Self::Whole(chunk) => chunk.contig(),
            Self::Part(segment) => segment.contig(),
        }
    }

    pub fn vcf(&self) -> &str {
        match self {
            Self::Whole(chunk) => chunk.vcf(),
            Self::Part(segment) => segment.vcf(),
        }
    }

    pub fn correspondingInterval(&self) -> NativeResult<Interval> {
        Ok(Interval::new(self.contig(), self.start(), self.stop()?))
    }

    pub fn toString(&self) -> NativeResult<String> {
        if let Self::Whole(chunk) = self {
            return chunk.toString();
        }
        let name = self.vcf();
        Ok(format!(
            "{}::{}:{}-{}",
            name,
            self.contig().unwrap_or("null"),
            self.start(),
            self.stop()?
        ))
    }

    pub fn ofWholeSequence(sequence: SAMSequenceRecord, vcf: impl AsRef<str>) -> Self {
        Self::Whole(Arc::new(SequenceSizedChunk::new(sequence, vcf)))
    }
}

#[derive(Debug)]
pub struct SequenceSizedChunk {
    sequence: SAMSequenceRecord,
    vcf: String,
}

impl SequenceSizedChunk {
    pub fn new(sequence: SAMSequenceRecord, vcf: impl AsRef<str>) -> Self {
        Self {
            sequence,
            vcf: vcf.as_ref().to_owned(),
        }
    }

    pub fn toString(&self) -> NativeResult<String> {
        let name = self.vcf();
        Ok(format!(
            "{}::{}:1-{}",
            name,
            self.contig().unwrap_or("null"),
            self.stop()
        ))
    }

    pub fn start(&self) -> i32 {
        1
    }

    pub fn stop(&self) -> i32 {
        self.sequence.getSequenceLength()
    }

    pub fn contig(&self) -> Option<&str> {
        self.sequence.getSequenceName()
    }

    pub fn vcf(&self) -> &str {
        &self.vcf
    }
}
