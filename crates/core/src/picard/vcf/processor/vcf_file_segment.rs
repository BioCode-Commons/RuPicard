//! Port of `picard/vcf/processor/VcfFileSegment.java` (owner: T27).

#![allow(non_snake_case)]

use super::vcf_file_segment_generator::SubSegment;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{SAMSequenceRecord, util::Interval};
use std::path::{Path, PathBuf};
use std::sync::Arc;

// java.io.File folds duplicate separators but leaves "." and ".." intact.
pub(super) fn file_path(input: &Path) -> PathBuf {
    let Some(raw) = input.to_str() else {
        return input.to_owned();
    };
    if !raw.contains("//") && !raw.ends_with('/') {
        return input.to_owned();
    }
    let mut path = PathBuf::new();
    if input.is_absolute() {
        path.push("/");
    }
    for part in raw.split('/').filter(|s| !s.is_empty()) {
        path.push(part);
    }
    path
}

#[derive(Clone, Debug)]
pub enum VcfFileSegment {
    Whole(Arc<SequenceSizedChunk>),
    Part(SubSegment),
}

impl VcfFileSegment {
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

    pub fn vcf(&self) -> &Path {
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
        let path = self.vcf().to_string_lossy();
        let name = path.rsplit('/').next().unwrap_or("");
        Ok(format!(
            "{}::{}:{}-{}",
            name,
            self.contig().unwrap_or("null"),
            self.start(),
            self.stop()?
        ))
    }

    pub fn ofWholeSequence(sequence: SAMSequenceRecord, vcf: impl AsRef<Path>) -> Self {
        Self::Whole(Arc::new(SequenceSizedChunk::new(sequence, vcf)))
    }
}

#[derive(Debug)]
pub struct SequenceSizedChunk {
    sequence: SAMSequenceRecord,
    vcf: PathBuf,
}

impl SequenceSizedChunk {
    pub fn new(sequence: SAMSequenceRecord, vcf: impl AsRef<Path>) -> Self {
        Self {
            sequence,
            vcf: file_path(vcf.as_ref()),
        }
    }

    pub fn toString(&self) -> NativeResult<String> {
        let path = if self.vcf.as_os_str().is_empty() {
            std::env::current_dir()?
        } else if self.vcf.is_absolute() {
            self.vcf.clone()
        } else {
            std::env::current_dir()?.join(&self.vcf)
        };
        let name = path.display();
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

    pub fn vcf(&self) -> &Path {
        &self.vcf
    }
}
