//! Port of picard/cmdline/StandardOptionDefinitions.java.

#[derive(Default)]
pub struct StandardOptionDefinitions;

impl StandardOptionDefinitions {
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
    /// Public field names and values in declaration order.
    pub const FIELDS: [(&str, &str); 19] = [
        ("INPUT_SHORT_NAME", Self::INPUT_SHORT_NAME),
        ("OUTPUT_SHORT_NAME", Self::OUTPUT_SHORT_NAME),
        ("REFERENCE_SHORT_NAME", Self::REFERENCE_SHORT_NAME),
        ("SAMPLE_ALIAS_SHORT_NAME", Self::SAMPLE_ALIAS_SHORT_NAME),
        ("LIBRARY_NAME_SHORT_NAME", Self::LIBRARY_NAME_SHORT_NAME),
        (
            "EXPECTED_INSERT_SIZE_SHORT_NAME",
            Self::EXPECTED_INSERT_SIZE_SHORT_NAME,
        ),
        ("LANE_SHORT_NAME", Self::LANE_SHORT_NAME),
        (
            "SEQUENCE_DICTIONARY_SHORT_NAME",
            Self::SEQUENCE_DICTIONARY_SHORT_NAME,
        ),
        ("METRICS_FILE_SHORT_NAME", Self::METRICS_FILE_SHORT_NAME),
        ("ASSUME_SORTED_SHORT_NAME", Self::ASSUME_SORTED_SHORT_NAME),
        (
            "ASSUME_SORT_ORDER_SHORT_NAME",
            Self::ASSUME_SORT_ORDER_SHORT_NAME,
        ),
        ("PF_READS_ONLY_SHORT_NAME", Self::PF_READS_ONLY_SHORT_NAME),
        (
            "MINIMUM_MAPPING_QUALITY_SHORT_NAME",
            Self::MINIMUM_MAPPING_QUALITY_SHORT_NAME,
        ),
        ("READ_GROUP_ID_SHORT_NAME", Self::READ_GROUP_ID_SHORT_NAME),
        (
            "PROGRAM_RECORD_ID_SHORT_NAME",
            Self::PROGRAM_RECORD_ID_SHORT_NAME,
        ),
        ("MINIMUM_LOD_SHORT_NAME", Self::MINIMUM_LOD_SHORT_NAME),
        ("SORT_ORDER_SHORT_NAME", Self::SORT_ORDER_SHORT_NAME),
        (
            "USE_ORIGINAL_QUALITIES_SHORT_NAME",
            Self::USE_ORIGINAL_QUALITIES_SHORT_NAME,
        ),
        (
            "ALTERNATE_QUALITY_ATTRIBUTE_SHORT_NAME",
            Self::ALTERNATE_QUALITY_ATTRIBUTE_SHORT_NAME,
        ),
    ];
}

// Keep the module-level names used by existing command definitions.
pub const INPUT_SHORT_NAME: &str = StandardOptionDefinitions::INPUT_SHORT_NAME;
pub const OUTPUT_SHORT_NAME: &str = StandardOptionDefinitions::OUTPUT_SHORT_NAME;
pub const REFERENCE_SHORT_NAME: &str = StandardOptionDefinitions::REFERENCE_SHORT_NAME;
pub const SAMPLE_ALIAS_SHORT_NAME: &str = StandardOptionDefinitions::SAMPLE_ALIAS_SHORT_NAME;
pub const LIBRARY_NAME_SHORT_NAME: &str = StandardOptionDefinitions::LIBRARY_NAME_SHORT_NAME;
pub const EXPECTED_INSERT_SIZE_SHORT_NAME: &str =
    StandardOptionDefinitions::EXPECTED_INSERT_SIZE_SHORT_NAME;
pub const LANE_SHORT_NAME: &str = StandardOptionDefinitions::LANE_SHORT_NAME;
pub const SEQUENCE_DICTIONARY_SHORT_NAME: &str =
    StandardOptionDefinitions::SEQUENCE_DICTIONARY_SHORT_NAME;
pub const METRICS_FILE_SHORT_NAME: &str = StandardOptionDefinitions::METRICS_FILE_SHORT_NAME;
pub const ASSUME_SORTED_SHORT_NAME: &str = StandardOptionDefinitions::ASSUME_SORTED_SHORT_NAME;
pub const ASSUME_SORT_ORDER_SHORT_NAME: &str =
    StandardOptionDefinitions::ASSUME_SORT_ORDER_SHORT_NAME;
pub const PF_READS_ONLY_SHORT_NAME: &str = StandardOptionDefinitions::PF_READS_ONLY_SHORT_NAME;
pub const MINIMUM_MAPPING_QUALITY_SHORT_NAME: &str =
    StandardOptionDefinitions::MINIMUM_MAPPING_QUALITY_SHORT_NAME;
pub const READ_GROUP_ID_SHORT_NAME: &str = StandardOptionDefinitions::READ_GROUP_ID_SHORT_NAME;
pub const PROGRAM_RECORD_ID_SHORT_NAME: &str =
    StandardOptionDefinitions::PROGRAM_RECORD_ID_SHORT_NAME;
pub const MINIMUM_LOD_SHORT_NAME: &str = StandardOptionDefinitions::MINIMUM_LOD_SHORT_NAME;
pub const SORT_ORDER_SHORT_NAME: &str = StandardOptionDefinitions::SORT_ORDER_SHORT_NAME;
pub const USE_ORIGINAL_QUALITIES_SHORT_NAME: &str =
    StandardOptionDefinitions::USE_ORIGINAL_QUALITIES_SHORT_NAME;
pub const ALTERNATE_QUALITY_ATTRIBUTE_SHORT_NAME: &str =
    StandardOptionDefinitions::ALTERNATE_QUALITY_ATTRIBUTE_SHORT_NAME;
