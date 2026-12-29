//! Names of commands that are used in several places.

pub(in crate::cli) const ADAPTER_COMMAND: &str = "MarkIlluminaAdapters";
pub(in crate::cli) const MATE_CIGAR: &str = "MarkDuplicatesWithMateCigar";
pub(in crate::cli) const SAM_ERROR: &str = "CollectSamErrorMetrics";
pub(in crate::cli) const EXTRACT_COMMAND: &str = "ExtractIlluminaBarcodes";
pub(in crate::cli) const BASECALLS_TO_FASTQ: &str = "IlluminaBasecallsToFastq";
pub(in crate::cli) const BASECALLS_TO_SAM: &str = "IlluminaBasecallsToSam";
pub(in crate::cli) const HISEQ_COMMAND: &str = "CollectHiSeqXPfFailMetrics";
pub(in crate::cli) const ELC: &str = "EstimateLibraryComplexity";
pub(in crate::cli) const MARK_DUPLICATES: &str = "MarkDuplicates";
pub(in crate::cli) const TILE_SAMPLE: &str = "PositionBasedDownsampleSam";
pub(in crate::cli) const BAIT_DESIGNER: &str = "BaitDesigner";
pub(in crate::cli) const TO_FASTQ: &str = "SamToFastq";
pub(in crate::cli) const TO_TAGS: &str = "SamToFastqWithTags";
pub(in crate::cli) const SIMPLE_MATE: &str = "SimpleMarkDuplicatesWithMateCigar";
pub(in crate::cli) const UMI_MATE: &str = "UmiAwareMarkDuplicatesWithMateCigar";
