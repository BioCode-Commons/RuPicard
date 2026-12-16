//! Port of `picard/cmdline/StandardOptionDefinitions.java` (owner: S0C): the
//! standard short option names. Barclay reads them from the stock tool
//! classes; Rust uses them where Picard code builds an argument name.

/// `INPUT_SHORT_NAME`.
pub const INPUT_SHORT_NAME: &str = "I";
/// `OUTPUT_SHORT_NAME`.
pub const OUTPUT_SHORT_NAME: &str = "O";
/// `REFERENCE_SHORT_NAME`.
pub const REFERENCE_SHORT_NAME: &str = "R";
/// `SAMPLE_ALIAS_SHORT_NAME`.
pub const SAMPLE_ALIAS_SHORT_NAME: &str = "ALIAS";
/// `LIBRARY_NAME_SHORT_NAME`.
pub const LIBRARY_NAME_SHORT_NAME: &str = "LIB";
/// `EXPECTED_INSERT_SIZE_SHORT_NAME`.
pub const EXPECTED_INSERT_SIZE_SHORT_NAME: &str = "INSERT";
/// `LANE_SHORT_NAME`.
pub const LANE_SHORT_NAME: &str = "L";
/// `SEQUENCE_DICTIONARY_SHORT_NAME`.
pub const SEQUENCE_DICTIONARY_SHORT_NAME: &str = "SD";
/// `METRICS_FILE_SHORT_NAME`.
pub const METRICS_FILE_SHORT_NAME: &str = "M";
/// `ASSUME_SORTED_SHORT_NAME`.
pub const ASSUME_SORTED_SHORT_NAME: &str = "AS";
/// `ASSUME_SORT_ORDER_SHORT_NAME`.
pub const ASSUME_SORT_ORDER_SHORT_NAME: &str = "ASO";
/// `PF_READS_ONLY_SHORT_NAME`.
pub const PF_READS_ONLY_SHORT_NAME: &str = "PF";
/// `MINIMUM_MAPPING_QUALITY_SHORT_NAME`.
pub const MINIMUM_MAPPING_QUALITY_SHORT_NAME: &str = "MQ";
/// `READ_GROUP_ID_SHORT_NAME`.
pub const READ_GROUP_ID_SHORT_NAME: &str = "RG";
/// `PROGRAM_RECORD_ID_SHORT_NAME`.
pub const PROGRAM_RECORD_ID_SHORT_NAME: &str = "PG";
/// `MINIMUM_LOD_SHORT_NAME`.
pub const MINIMUM_LOD_SHORT_NAME: &str = "LOD";
/// `SORT_ORDER_SHORT_NAME`.
pub const SORT_ORDER_SHORT_NAME: &str = "SO";
/// `USE_ORIGINAL_QUALITIES_SHORT_NAME`.
pub const USE_ORIGINAL_QUALITIES_SHORT_NAME: &str = "OQ";
/// `ALTERNATE_QUALITY_ATTRIBUTE_SHORT_NAME`.
pub const ALTERNATE_QUALITY_ATTRIBUTE_SHORT_NAME: &str = "AQA";
