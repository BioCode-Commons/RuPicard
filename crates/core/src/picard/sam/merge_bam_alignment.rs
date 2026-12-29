//! Native Picard MergeBamAlignment. The input already contains the aligner's output.
// Copyright (c) 2009 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]
use super::{
    abstract_alignment_merger::UnmappingReadStrategy,
    best_end_mapq_primary_alignment_strategy::BestEndMapqPrimaryAlignmentStrategy,
    best_mapq_primary_alignment_selection_strategy::BestMapqPrimaryAlignmentSelectionStrategy,
    earliest_fragment_primary_alignment_selection_strategy::EarliestFragmentPrimaryAlignmentSelectionStrategy,
    most_distant_primary_alignment_selection_strategy::MostDistantPrimaryAlignmentSelectionStrategy,
    primary_alignment_selection_strategy::PrimaryAlignmentSelectionStrategy,
    sam_alignment_merger::SamAlignmentMerger,
};
use crate::{
    helpers::hts_records::AlignmentIo, picard::cmdline::command_line_program::NativeResult,
};
use ruhtsjdk::htsjdk::samtools::{SAMProgramRecord, SAMRecord, SAMSequenceDictionary};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum PrimaryAlignmentStrategy {
    #[default]
    BestMapq,
    EarliestFragment,
    BestEndMapq,
    MostDistant,
}
impl PrimaryAlignmentStrategy {
    pub fn new(name: &str) -> NativeResult<Self> {
        Ok(match name {
            "BestMapq" => Self::BestMapq,
            "EarliestFragment" => Self::EarliestFragment,
            "BestEndMapq" => Self::BestEndMapq,
            "MostDistant" => Self::MostDistant,
            _ => {
                return Err(format!(
                    "No enum constant picard.sam.MergeBamAlignment.PrimaryAlignmentStrategy.{name}"
                )
                .into());
            }
        })
    }
    pub fn getHelpDoc(self) -> &'static str {
        match self {
            Self::BestMapq => {
                "Expects that multiple alignments will be correlated with HI tag, and prefers the pair of alignments with the largest MAPQ, in the absence of a primary selected by the aligner."
            }
            Self::EarliestFragment => {
                "Prefers the alignment which maps the earliest base in the read. Note that EarliestFragment may not be used for paired reads."
            }
            Self::BestEndMapq => {
                "Appropriate for cases in which the aligner is not pair-aware, and does not output the HI tag. It simply picks the alignment for each end with the highest MAPQ, and makes those alignments primary, regardless of whether the two alignments make sense together."
            }
            Self::MostDistant => {
                "Appropriate for a non-pair-aware aligner. Picks the alignment pair with the largest insert size. If all alignments would be chimeric, it picks the alignments for each end with the best MAPQ. "
            }
        }
    }
    pub fn newInstance(self) -> Box<dyn PrimaryAlignmentSelectionStrategy> {
        match self {
            Self::BestMapq => Box::<BestMapqPrimaryAlignmentSelectionStrategy>::default(),
            Self::EarliestFragment => {
                Box::<EarliestFragmentPrimaryAlignmentSelectionStrategy>::default()
            }
            Self::BestEndMapq => Box::<BestEndMapqPrimaryAlignmentStrategy>::default(),
            Self::MostDistant => Box::<MostDistantPrimaryAlignmentSelectionStrategy>::default(),
        }
    }
}

#[derive(Clone)]
pub struct MergeBamAlignment {
    pub io: AlignmentIo,
    pub unmapped: String,
    pub output: String,
    pub aligned: Vec<String>,
    pub read1: Vec<String>,
    pub read2: Vec<String>,
    pub program_id: Option<String>,
    pub program_version: Option<String>,
    pub program_command: Option<String>,
    pub program_name: Option<String>,
    pub paired_run: Option<bool>,
    pub jump_size: Option<i32>,
    pub add_pg: bool,
    pub clip_adapters: bool,
    pub bisulfite: bool,
    pub aligned_only: bool,
    pub max_gaps: i32,
    pub retain: Vec<String>,
    pub remove: Vec<String>,
    pub reverse: Vec<String>,
    pub revcomp: Vec<String>,
    pub read1_trim: i32,
    pub read2_trim: i32,
    pub orientations: Vec<PairOrientation>,
    pub keep_proper: bool,
    pub sort_order: SortOrder,
    pub strategy: PrimaryAlignmentStrategy,
    pub clip_overlap: bool,
    pub hard_clip: bool,
    pub include_secondary: bool,
    pub mate_cigar: bool,
    pub unmap_contaminant: bool,
    pub min_unclipped: i32,
    pub matching_tags: Vec<String>,
    pub unmapping: Option<UnmappingReadStrategy>,
}
impl Default for MergeBamAlignment {
    fn default() -> Self {
        let tags = |list: &[&str]| list.iter().map(|t| (*t).to_owned()).collect();
        Self {
            io: AlignmentIo::default(),
            unmapped: String::new(),
            output: String::new(),
            aligned: vec![],
            read1: vec![],
            read2: vec![],
            program_id: None,
            program_version: None,
            program_command: None,
            program_name: None,
            paired_run: Some(true),
            jump_size: None,
            add_pg: true,
            clip_adapters: true,
            bisulfite: false,
            aligned_only: false,
            max_gaps: 1,
            retain: vec![],
            remove: vec![],
            reverse: tags(SAMRecord::TAGS_TO_REVERSE),
            revcomp: tags(SAMRecord::TAGS_TO_REVERSE_COMPLEMENT),
            read1_trim: 0,
            read2_trim: 0,
            orientations: vec![],
            keep_proper: false,
            sort_order: SortOrder::coordinate,
            strategy: PrimaryAlignmentStrategy::default(),
            clip_overlap: true,
            hard_clip: false,
            include_secondary: true,
            mate_cigar: true,
            unmap_contaminant: false,
            min_unclipped: 32,
            matching_tags: tags(SAMSequenceDictionary::DEFAULT_DICTIONARY_EQUAL_TAG),
            unmapping: Some(UnmappingReadStrategy::DO_NOT_CHANGE),
        }
    }
}
impl MergeBamAlignment {
    pub fn requiresReference() -> bool {
        true
    }
    pub fn doWork(&mut self) -> NativeResult<i32> {
        let program = self.program_id.as_ref().map(|id| {
            let mut record = SAMProgramRecord::new(id);
            record.setProgramVersion(self.program_version.as_deref());
            record.setCommandLine(self.program_command.as_deref());
            record.setProgramName(self.program_name.as_deref());
            record
        });
        if self.jump_size.is_some() {
            self.orientations = vec![PairOrientation::RF];
        } else if self.orientations.is_empty() {
            self.orientations.push(PairOrientation::FR);
        }
        let mut merger = SamAlignmentMerger::newWithStrategy(self.clone(), program)?;
        {
            let base = merger.base.get_mut();
            base.setClipOverlappingReads(self.clip_overlap);
            base.setHardClipOverlappingReads(self.hard_clip);
            base.setMaxRecordsInRam(self.io.max_records.unwrap_or(500000));
            base.setKeepAlignerProperPairFlags(self.keep_proper);
            base.setIncludeSecondaryAlignments(self.include_secondary);
            base.setAttributesToReverse(self.reverse.clone());
            base.setAttributesToReverseComplement(self.revcomp.clone());
            base.setAddPGTagToReads(self.add_pg);
        }
        merger.mergeAlignment()?;
        merger.base.get_mut().close();
        Ok(0)
    }
    pub fn customCommandLineValidation(&self) -> Option<Vec<String>> {
        let group = [
            self.program_id.is_some(),
            self.program_version.is_some(),
            self.program_command.is_some(),
        ];
        let (r1, r2) = (!self.read1.is_empty(), !self.read2.is_empty());
        let msg = if group.iter().any(|v| *v) && !group.iter().all(|v| *v) {
            "PROGRAM_RECORD_ID, PROGRAM_GROUP_VERSION, and PROGRAM_GROUP_COMMAND_LINE must all be supplied or none should be included."
        } else if r1 != r2 {
            "READ1_ALIGNED_BAM and READ2_ALIGNED_BAM must both be supplied or neither should be included.  For single-end read use ALIGNED_BAM."
        } else if self.aligned.is_empty() && !(r1 && r2) {
            "Either ALIGNED_BAM or the combination of READ1_ALIGNED_BAM and READ2_ALIGNED_BAM must be supplied."
        } else {
            return None;
        };
        Some(vec![msg.to_owned()])
    }
}
pub use ruhtsjdk::htsjdk::samtools::{PairOrientation, SortOrder};
