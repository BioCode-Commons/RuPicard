//! Standalone commands. This entry point must never dispatch to the JVM.
#[cfg(test)]
use crate::ARG_SCHEMA;
use crate::{argschema::ArgSchema, preflight, registry::TOOLS};
use rupicard_core::helpers::hts_records::AlignmentIo;
use rupicard_core::picard::analysis::{
    adapter_utility::DEFAULT_ADAPTER_SEQUENCE,
    chimera_util::{DEFAULT_EXPECTED_ORIENTATIONS, DEFAULT_INSERT_SIZE_LIMIT},
    collect_alignment_summary_metrics::CollectAlignmentSummaryMetrics,
    collect_base_distribution_by_cycle::CollectBaseDistributionByCycle,
    collect_gc_bias_metrics::CollectGcBiasMetrics,
    collect_insert_size_metrics::CollectInsertSizeMetrics,
    collect_jumping_library_metrics::CollectJumpingLibraryMetrics,
    collect_quality_yield_metrics::{CollectQualityYieldMetrics, metrics_file},
    collect_quality_yield_metrics_flow::CollectQualityYieldMetricsFlow,
    collect_quality_yield_metrics_snvq::CollectQualityYieldMetricsSNVQ,
    collect_raw_wgs_metrics::CollectRawWgsMetrics,
    collect_rrbs_metrics::CollectRrbsMetrics,
    collect_umi_prevalence_metrics::CollectUmiPrevalenceMetrics,
    collect_wgs_metrics::CollectWgsMetrics,
    collect_wgs_metrics_with_non_zero_coverage::CollectWgsMetricsWithNonZeroCoverage,
    compare_metrics::CompareMetrics,
    directed::{
        collect_hs_metrics::CollectHsMetrics,
        collect_targeted_metrics::{CollectTargetedMetrics, PanelOptions},
        collect_targeted_pcr_metrics::CollectTargetedPcrMetrics,
    },
    mean_quality_by_cycle::MeanQualityByCycle,
    metric_accumulation_level::MetricAccumulationLevel,
    quality_score_distribution::QualityScoreDistribution,
    single_pass_sam_program::{CycleOutput, SinglePassSamProgram},
};
use rupicard_core::picard::arrays::collect_arrays_variant_calling_metrics::CollectArraysVariantCallingMetrics;
use rupicard_core::picard::arrays::combine_genotyping_array_vcfs::CombineGenotypingArrayVcfs;
use rupicard_core::picard::arrays::create_baf_regress_metrics_file::CreateBafRegressMetricsFile;
use rupicard_core::picard::arrays::create_verify_id_intensity_contamination_metrics_file::CreateVerifyIDIntensityContaminationMetricsFile;
use rupicard_core::picard::arrays::gtc_to_vcf::GtcToVcf;
use rupicard_core::picard::arrays::illumina::bpm_to_normalization_manifest_csv::BpmToNormalizationManifestCsv;
use rupicard_core::picard::arrays::illumina::compare_gtc_files::CompareGtcFiles;
use rupicard_core::picard::arrays::illumina::create_extended_illumina_manifest::CreateExtendedIlluminaManifest;
use rupicard_core::picard::arrays::merge_ped_into_vcf::MergePedIntoVcf;
use rupicard_core::picard::arrays::vcf_to_adpc::VcfToAdpc;
use rupicard_core::picard::cmdline::argumentcollections::reference_argument_collection::ReferenceArgumentCollection;
use rupicard_core::picard::cmdline::command_line_program::{
    NativeCommandLine, native_date_text, native_double_text, native_file_name, parse_native_double,
    parse_native_integer, parse_native_long,
};
use rupicard_core::picard::fastq::bam_to_bfq::BamToBfq;
use rupicard_core::picard::flow::flow_based_argument_collection::FlowBasedArgumentCollection;
use rupicard_core::picard::illumina::collect_illumina_basecalling_metrics::CollectIlluminaBasecallingMetrics;
use rupicard_core::picard::illumina::quality::collect_hi_seq_x_pf_fail_metrics::CollectHiSeqXPfFailMetrics;
use rupicard_core::picard::illumina::{
    check_illumina_directory::CheckIlluminaDirectory, parser::illumina_data_type::IlluminaDataType,
};
use rupicard_core::picard::illumina::{
    collect_illumina_lane_metrics::{CollectIlluminaLaneMetrics, validation_policy},
    parser::read_structure::ReadStructure,
};
use rupicard_core::picard::sam::add_comments_to_bam::AddCommentsToBam;
use rupicard_core::picard::sam::calculate_read_group_checksum::CalculateReadGroupChecksum;
use rupicard_core::picard::sam::downsample_sam::DownsampleSam;
use rupicard_core::picard::sam::sam_error_metric::{
    collect_sam_error_metrics::{CollectSamErrorMetrics, DEFAULT_DIRECTIVES},
    error_type::ErrorType,
    read_base_stratification::Stratifier,
};
use rupicard_core::picard::sam::{
    add_oa_tag::AddOATag,
    add_or_replace_read_groups::AddOrReplaceReadGroups,
    clean_sam::CleanSam,
    compare_sa_ms::CompareSAMs,
    fastq_to_sam::FastqToSam,
    fix_mate_information::FixMateInformation,
    gather_bam_files::GatherBamFiles,
    markduplicates::check_duplicate_marking::{CheckDuplicateMarking, Mode as DuplicateMode},
    markduplicates::collect_duplicate_metrics::CollectDuplicateMetrics,
    markduplicates::estimate_library_complexity::EstimateLibraryComplexity,
    markduplicates::mark_duplicates::{MarkDuplicates, ScoringStrategy, ValidationStringency},
    markduplicates::mark_duplicates_for_flow_argument_collection::{
        FLOW_DUPLICATE_SELECTION_STRATEGY as FlowStrategy, MarkDuplicatesForFlowArgumentCollection,
    },
    markduplicates::simple_mark_duplicates_with_mate_cigar::SimpleMarkDuplicatesWithMateCigar,
    markduplicates::umi_aware_mark_duplicates_with_mate_cigar::UmiAwareMarkDuplicatesWithMateCigar,
    markduplicates::util::abstract_optical_duplicate_finder_command_line_program::AbstractOpticalDuplicateFinderCommandLineProgram as OpticalCommand,
    position_based_downsample_sam::PositionBasedDownsampleSam,
    reorder_sam::ReorderSam,
    replace_sam_header::ReplaceSamHeader,
    revert_original_base_qualities_and_add_mate_cigar::RevertOriginalBaseQualitiesAndAddMateCigar,
    sam_format_converter::SamFormatConverter,
    sam_to_fastq::SamToFastq,
    sam_to_fastq_with_tags::SamToFastqWithTags,
    set_nm_and_uq_tags::SetNmAndUqTags,
    set_nm_md_and_uq_tags::SetNmMdAndUqTags,
    sort_sam::{SortOrder, SortSam},
    split_sam_by_library::SplitSamByLibrary,
    split_sam_by_number_of_reads::{SplitOptions, SplitSamByNumberOfReads},
    util::read_name_parser::ReadNameParser,
    util::sam_comparison_argument_collection::SAMComparisonArgumentCollection,
    view_sam::{Selection, ViewSam},
};
use rupicard_core::picard::util::accumulate_quality_yield_metrics::AccumulateQualityYieldMetrics;
use rupicard_core::picard::util::bait_designer::{
    BaitDesigner, BaitDesignerOptions, DesignStrategy,
};
use rupicard_core::picard::util::{
    interval_list::interval_list_scatter_mode::IntervalListScatterMode,
    interval_list_tools::{Action, IntervalListTools},
    scatter_intervals_by_ns::ScatterIntervalsByNs,
};
use rupicard_core::picard::{
    cmdline::command_line_program::{
        CommandLineProgram, NativeProgram, NativeResult, ParsedLaunch, ParserKind, ParserSession,
        local_path,
    },
    reference::{
        extract_sequences::ExtractSequences, non_n_fasta_size::NonNFastaSize,
        normalize_fasta::NormalizeFasta,
    },
    sam::{
        bam_index_stats::BamIndexStats,
        build_bam_index::BuildBamIndex,
        check_terminator_block::{CheckError, CheckTerminatorBlock},
    },
};
use rupicard_core::picard::{
    sam::create_sequence_dictionary::CreateSequenceDictionary,
    util::{
        bed_to_interval_list::BedToIntervalList, interval_list_to_bed::IntervalListToBed,
        lift_over_interval_list::LiftOverIntervalList,
    },
    vcf::{
        accumulate_variant_calling_metrics::AccumulateVariantCallingMetrics,
        collect_variant_calling_metrics::CollectVariantCallingMetrics,
        fix_vcf_header::FixVcfHeader, gather_vcfs::GatherVcfs,
        genotype_concordance::GenotypeConcordance, make_sites_only_vcf::MakeSitesOnlyVcf,
        make_vcf_sample_name_map::MakeVcfSampleNameMap,
        mendelian_violations::find_mendelian_violations::FindMendelianViolations,
        merge_vcfs::MergeVcfs, rename_sample_in_vcf::RenameSampleInVcf, sort_vcf::SortVcf,
        split_vcfs::SplitVcfs, update_vcf_sequence_dictionary::UpdateVcfSequenceDictionary,
        vcf_format_converter::VcfFormatConverter, vcf_to_interval_list::VcfToIntervalList,
    },
};
use rupicard_core::picard::{util::liftover_utils::LiftoverUtils, vcf::liftover_vcf::LiftoverVcf};
use std::{collections::BTreeMap, path::Path};

use rupicard_core::picard::cmdline::picard_command_line::{PicardCommandLine, argument_whitespace};
use rupicard_core::picard::{
    analysis::{
        collect_rna_seq_metrics::CollectRnaSeqMetrics,
        directed::rna_seq_metrics_collector::StrandSpecificity,
    },
    illumina::mark_illumina_adapters::MarkIlluminaAdapters,
    sam::{
        markduplicates::mark_duplicates_with_mate_cigar::MarkDuplicatesWithMateCigar,
        merge_sam_files::MergeSamFiles,
    },
    util::illumina_util::IlluminaAdapterPair,
};

use crate::argschema::ArgDef;
use std::{collections::HashSet, fs};

#[derive(Clone, Copy, PartialEq, Eq, Default)]
enum Host {
    #[default]
    Picard,
    Gatk,
}

impl Host {
    fn version(self) -> &'static str {
        match self {
            Self::Picard => "Version:3.5.0",
            Self::Gatk => "Version:4.7.0.0",
        }
    }
}

// GATK's launcher sets samjdk.compression_level before constructing Picard.
const GATK_COMPRESSION: &str = "2";

/// Estimate Runtime.maxMemory for the 64-bit G1 defaults used by GATK 4.7.
/// Only the tool whose constructor uses the heap size requests this value.
fn jvm_heap_bytes(size: &str) -> Option<u64> {
    const HEAP_SIZES: [&str; 12] = [
        "64m", "128m", "256m", "512m", "1g", "2g", "4g", "8g", "16g", "32g", "64g", "128g",
    ];
    HEAP_SIZES.contains(&size).then(|| {
        let (digits, unit) = size.split_at(size.len() - 1);
        let n: u64 = digits.parse().unwrap_or(0);
        n << if unit == "m" { 20 } else { 30 }
    })
}

fn gatk_max_heap() -> Option<u64> {
    let mut initial = 0;
    if let Some(raw) = std::env::var_os("RUGATK_LAUNCHER_JVM_OPTIONS") {
        for token in raw.to_string_lossy().lines().rev() {
            if let Some(size) = token.strip_prefix("-Xmx") {
                return jvm_heap_bytes(size);
            }
            if let Some(size) = token.strip_prefix("-Xms")
                && initial == 0
                && let Some(bytes) = jvm_heap_bytes(size)
            {
                initial = bytes;
            }
        }
    }
    if !cfg!(all(target_os = "linux", target_pointer_width = "64")) {
        return None;
    }
    let physical = fs::read_to_string("/proc/meminfo")
        .ok()?
        .lines()
        .find_map(|line| line.strip_prefix("MemTotal:"))?
        .split_whitespace()
        .next()?
        .parse::<u64>()
        .ok()?
        .checked_mul(1024)?;
    let limit = [
        "/sys/fs/cgroup/memory.max",
        "/sys/fs/cgroup/memory/memory.limit_in_bytes",
    ]
    .iter()
    .filter_map(|path| fs::read_to_string(path).ok()?.trim().parse::<u64>().ok())
    .filter(|&n| n > 0)
    .fold(physical, u64::min);
    // HotSpot 17 uses 25% of up to 128 GiB and keeps compressed references
    // addressable within 32 GiB, reserving the heap base and alignment guard.
    // Smaller machines may select a different collector and sizing policy.
    const MIB: u64 = 1 << 20;
    const GIB: u64 = 1 << 30;
    if limit < 2 * GIB {
        return None;
    }
    let cap = 32 * GIB - 2 * GIB - 32 * MIB;
    let bytes = (limit.min(128 * GIB) / 4).min(cap).max(initial);
    let alignment = (bytes / 2048).next_power_of_two().clamp(2 * MIB, 32 * MIB);
    Some(bytes.next_multiple_of(alignment))
}

fn gatk_max_records() -> Option<i32> {
    use rupicard_core::picard::sam::markduplicates::estimate_library_complexity::PairedReadSequence;
    let heap = gatk_max_heap()?;
    let bytes = PairedReadSequence::getSizeInBytes() as u64;
    // EstimateLibraryComplexity narrows the integer quotient before halving it.
    Some(((heap / bytes) as i32 / 2).min(i32::MAX - 32))
}

#[derive(Default)]
struct Options {
    host: Host,
    values: BTreeMap<String, Vec<String>>,
    // Program records retain the path spellings and unexpanded list arguments.
    supplied: BTreeMap<String, Vec<String>>,
    options_files: Vec<String>,
    legacy: bool,
    // Carry the validated HiSeq command through the two phases of instanceMain.
    hiseq: Option<Box<CollectHiSeqXPfFailMetrics>>,
    run_start_date: Option<i64>,
}

struct Argument<'a> {
    field: &'a ArgDef,
    raw: String,
    from_file: bool,
}

fn expands_list(field: &ArgDef, raw: &str) -> bool {
    field.collection && !field.special && (raw.ends_with(".list") || raw.ends_with(".args"))
}

// Picard legacy syntax uses Java field names for the flow argument collection.
fn legacy_name(key: &str) -> &str {
    match key {
        "Histogram_FILE" => "HISTOGRAM_FILE",
        "flow-ignore-t0-tag" => "IGNORET0TAG",
        "flow-fill-empty-bins-value" => "FILLINGVALUE",
        _ => key,
    }
}

const ADAPTER_COMMAND: &str = "MarkIlluminaAdapters";
const MATE_CIGAR: &str = "MarkDuplicatesWithMateCigar";
const SAM_ERROR: &str = "CollectSamErrorMetrics";
use rupicard_core::picard::illumina::{
    distance_metric::DistanceMetric, extract_illumina_barcodes::ExtractIlluminaBarcodes,
};
use rupicard_core::picard::{
    illumina::{
        cluster_data_to_sam_converter::PopulateBarcode,
        extract_barcodes_program::ExtractBarcodesProgram,
        illumina_basecalls_to_fastq::{IlluminaBasecallsToFastq, ReadNameFormat},
        illumina_basecalls_to_sam::IlluminaBasecallsToSam,
    },
    util::{clipping_utility::AdapterRef, illumina_util::IlluminaAdapterId},
};
const BCL_FASTQ: &str = "IlluminaBasecallsToFastq";
const BCL_SAM: &str = "IlluminaBasecallsToSam";
const EXTRACT_COMMAND: &str = "ExtractIlluminaBarcodes";
const HISEQ_COMMAND: &str = "CollectHiSeqXPfFailMetrics";
const ELC: &str = "EstimateLibraryComplexity";
const MARK_DUPLICATES: &str = "MarkDuplicates";
const TILE_SAMPLE: &str = "PositionBasedDownsampleSam";
const TO_FASTQ: &str = "SamToFastq";
const TO_TAGS: &str = "SamToFastqWithTags";
fn to_fastq(tool: &str) -> bool {
    matches!(tool, TO_FASTQ | TO_TAGS)
}
const SIMPLE_MATE: &str = "SimpleMarkDuplicatesWithMateCigar";
const UMI_MATE: &str = "UmiAwareMarkDuplicatesWithMateCigar";

fn panel_command(tool: &str) -> bool {
    matches!(tool, "CollectHsMetrics" | "CollectTargetedPcrMetrics")
}
fn wgs_command(tool: &str) -> bool {
    matches!(
        tool,
        "CollectWgsMetrics" | "CollectRawWgsMetrics" | "CollectWgsMetricsWithNonZeroCoverage"
    )
}

fn mate_command(tool: &str) -> bool {
    matches!(
        tool,
        ELC | MATE_CIGAR | MARK_DUPLICATES | SIMPLE_MATE | UMI_MATE
    )
}

// These tools share the optical duplicate argument collection. Even
// fields that are unused by Simple.doWork are parsed and appear in the header.
fn mate_default<'a>(tool: &'a str, key: &str) -> Option<&'a str> {
    Some(match key {
        "MIN_IDENTICAL_BASES" => "5",
        "MAX_DIFF_RATE" => "0.03",
        "MIN_MEAN_QUALITY" => "20",
        "MAX_GROUP_RATIO" => "500",
        "MAX_READ_LENGTH" => "0",
        "MIN_GROUP_COUNT" => "2",
        "MAX_EDIT_DISTANCE_TO_JOIN" => "1",
        "UMI_TAG_NAME" => "RX",
        "MAX_SEQUENCES_FOR_DISK_READ_ENDS_MAP" => "50000",
        "MAX_FILE_HANDLES_FOR_READ_ENDS_MAP" => "8000",
        "SORTING_COLLECTION_SIZE_RATIO" => "0.25",
        "TAGGING_POLICY" => "DontTag",
        "ADD_PG_TAG_TO_READS" | "CLEAR_DT" => "true",
        "FLOW_DUP_STRATEGY" => "FLOW_QUALITY_SUM_STRATEGY",
        "FLOW_UNPAIRED_END_UNCERTAINTY"
        | "FLOW_UNPAIRED_START_UNCERTAINTY"
        | "FLOW_SKIP_FIRST_N_FLOWS" => "0",
        "FLOW_EFFECTIVE_QUALITY_THRESHOLD" => "15",
        // MarkDuplicates() overrides the abstract parent's default.
        "MINIMUM_DISTANCE" => "-1",
        "SKIP_PAIRS_WITH_NO_MATE_CIGAR" => "true",
        "BLOCK_SIZE" => "100000",
        "DUPLICATE_SCORING_STRATEGY" if tool == MATE_CIGAR => "TOTAL_MAPPED_REFERENCE_LENGTH",
        "DUPLICATE_SCORING_STRATEGY" => "SUM_OF_BASE_QUALITIES",
        "PROGRAM_RECORD_ID" => "MarkDuplicates",
        "PROGRAM_GROUP_NAME" => tool,
        "READ_NAME_REGEX" => ReadNameParser::DEFAULT_READ_NAME_REGEX,
        "OPTICAL_DUPLICATE_PIXEL_DISTANCE" => "100",
        "MAX_OPTICAL_DUPLICATE_SET_SIZE" => "300000",
        _ => return None,
    })
}

fn vcf_order_command(tool: &str) -> bool {
    matches!(tool, "SortVcf" | "MergeVcfs")
}

fn alignment_options(tool: &str) -> bool {
    matches!(
        tool,
        "SortSam" | MARK_DUPLICATES | "CleanSam" | "BuildBamIndex"
    )
}

fn sam_sort_fix_or_merge(tool: &str) -> bool {
    matches!(tool, "SortSam" | "FixMateInformation" | "MergeSamFiles")
}

// ValidateSamFile uses the NIO path, including the final slash retained
// by UnixUriUtils for file:///...// and file:///...%2F. The reference
// option is converted to a File separately.
fn validation_path(raw: &str) -> NativeResult<std::path::PathBuf> {
    use rupicard_core::picard::nio::picard_hts_path::{PicardHtsPath, ResolvedPath};

    if raw.starts_with("file:/") {
        let resolved = PicardHtsPath::from_raw(Some(raw))
            .and_then(|p| p.toPath())
            .map_err(|e| e.toString().to_string())?;
        if let ResolvedPath::Local(path) = resolved {
            return Ok(path);
        }
    }
    if raw.contains("://") {
        return local_path(raw);
    }
    local_path(&native_file_name(raw))
}

fn standalone_metrics(tool: &str) -> bool {
    matches!(
        tool,
        "CollectAlignmentSummaryMetrics" | "CollectInsertSizeMetrics"
    )
}

fn extraction_command(tool: &str) -> bool {
    matches!(tool, "IdentifyContaminant" | "ExtractFingerprint")
}

fn mate_number_error(key: &str, kind: &str, value: &str, legacy: bool) -> String {
    if legacy {
        format!("Problem constructing {kind} from the string '{value}'.")
    } else {
        format!(
            "Argument {key} has a bad value: {value}. Failure constructing '{kind}' from the string '{value}'."
        )
    }
}

// The generated schema records boxed types for primitives. Restore the
// declaring class when the legacy parser tries to assign a primitive null.
fn mate_null_error(field: &ArgDef, legacy: bool) -> String {
    let key = field.long.as_str();
    if !legacy {
        return format!(
            "Illegal argument value: Argument '{key}' is not a nullable argument type."
        );
    }
    let owner = match key {
        "QUIET" | "CREATE_INDEX" | "USE_JDK_DEFLATER" | "USE_JDK_INFLATER" => {
            return format!(
                r#"java.lang.NullPointerException: Cannot invoke "java.lang.Boolean.booleanValue()" because "this.{key}" is null"#
            );
        }
        "REMOVE_DUPLICATE_INFORMATION" | "ALLOW_MULTIPLE_DOWNSAMPLING_DESPITE_WARNINGS" => {
            "picard.sam.PositionBasedDownsampleSam"
        }
        "OUTPUT_PER_RG"
        | "RE_REVERSE"
        | "INTERLEAVE"
        | "INCLUDE_NON_PF_READS"
        | "CLIPPING_MIN_LENGTH"
        | "READ1_TRIM"
        | "READ2_TRIM"
        | "INCLUDE_NON_PRIMARY_ALIGNMENTS" => "picard.sam.SamToFastq",
        "CREATE_MD5_FILE" | "COMPRESSION_LEVEL" => "picard.cmdline.CommandLineProgram",
        "MINIMUM_DISTANCE" | "SKIP_PAIRS_WITH_NO_MATE_CIGAR" | "BLOCK_SIZE" => {
            "picard.sam.markduplicates.MarkDuplicatesWithMateCigar"
        }
        "ADD_PG_TAG_TO_READS" => "picard.sam.util.PGTagArgumentCollection",
        "MAX_EDIT_DISTANCE_TO_JOIN" | "ALLOW_MISSING_UMIS" => {
            "picard.sam.markduplicates.UmiAwareMarkDuplicatesWithMateCigar"
        }
        "OPTICAL_DUPLICATE_PIXEL_DISTANCE" | "MAX_OPTICAL_DUPLICATE_SET_SIZE" => {
            "picard.sam.markduplicates.util.AbstractOpticalDuplicateFinderCommandLineProgram"
        }
        "ASSUME_SORTED" | "REMOVE_DUPLICATES" => {
            "picard.sam.markduplicates.util.AbstractMarkDuplicatesCommandLineProgram"
        }
        _ if key.starts_with("FLOW_") => {
            "picard.sam.markduplicates.MarkDuplicatesForFlowArgumentCollection"
        }
        _ if field.tool == ELC => "picard.sam.markduplicates.EstimateLibraryComplexity",
        _ => "picard.sam.markduplicates.MarkDuplicates",
    };
    let kind = match field.java_type.as_str() {
        "java.lang.Long" => "long",
        "java.lang.Double" => "double",
        "java.lang.Boolean" => "boolean",
        _ => "int",
    };
    format!(
        "java.lang.IllegalArgumentException: Can not set {kind} field {owner}.{key} to null value"
    )
}

fn check_mate_value(field: &ArgDef, raw: &str, legacy: bool) -> NativeResult<()> {
    let key = &field.long;
    let choices: &[&str] = match key.as_str() {
        "SORTING_COLLECTION_SIZE_RATIO" | "MAX_DIFF_RATE" | "FRACTION" => {
            parse_native_double(raw).map_err(|_| mate_number_error(key, "Double", raw, legacy))?;
            return Ok(());
        }
        "MAX_OPTICAL_DUPLICATE_SET_SIZE" | "STOP_AFTER" => {
            raw.parse::<i64>()
                .map_err(|_| mate_number_error(key, "Long", raw, legacy))?;
            return Ok(());
        }
        "ASSUME_SORT_ORDER" => &[
            "unsorted",
            "queryname",
            "coordinate",
            "duplicate",
            "unknown",
        ],
        "DUPLICATE_SCORING_STRATEGY" => &[
            "SUM_OF_BASE_QUALITIES",
            "TOTAL_MAPPED_REFERENCE_LENGTH",
            "RANDOM",
        ],
        "FLOW_DUP_STRATEGY" => &["FLOW_QUALITY_SUM_STRATEGY", "FLOW_END_QUALITY_STRATEGY"],
        "TAGGING_POLICY" => &["DontTag", "OpticalOnly", "All"],
        "VALIDATION_STRINGENCY" => &["STRICT", "LENIENT", "SILENT"],
        "VERBOSITY" => &["ERROR", "WARNING", "INFO", "DEBUG"],
        _ => return Ok(()),
    };
    if !choices.contains(&raw) {
        let ty = field
            .java_type
            .rsplit(['.', '$'])
            .next()
            .unwrap_or_default();
        let reason = format!("'{raw}' is not a valid value for {ty}.");
        if legacy {
            return Err(reason.into());
        }
        return Err(format!(
            "Argument {key} has a bad value: {raw}. {reason} Allowed values are Possible values: {{{}}}",
            choices.join(", ")
        ).into());
    }
    Ok(())
}

fn lookup<'a>(fields: &[&'a ArgDef], name: &str, legacy: bool) -> Option<&'a ArgDef> {
    let matches = |alias: &str| {
        if legacy {
            name.eq_ignore_ascii_case(legacy_name(alias))
        } else {
            name == alias
        }
    };
    fields.iter().copied().find(|f| {
        f.long != "SAM_FILES"
            && (!legacy || !f.special)
            && (matches(&f.long) || f.aliases.iter().any(|a| matches(a)))
    })
}

// The legacy parser expands the file exactly where its option appears. Unknown
// fields in a shared options file are allowed, and explicit values override it.
fn legacy_arguments<'a>(
    fields: &[&'a ArgDef],
    tokens: &[String],
    files: &mut Vec<String>,
) -> NativeResult<Vec<Argument<'a>>> {
    let mut stack = vec![(
        None,
        tokens
            .iter()
            .cloned()
            .collect::<std::collections::VecDeque<_>>(),
    )];
    let mut active = HashSet::new();
    let mut result = Vec::new();
    while let Some((file, lines)) = stack.last_mut() {
        let Some(token) = lines.pop_front() else {
            if let Some(path) = file.take() {
                active.remove(&path);
            }
            stack.pop();
            continue;
        };
        let from_file = file.is_some();
        if from_file && (token.starts_with('#') || token.trim().is_empty()) {
            continue;
        }
        // Barclay treats SAM_FILES as the positional list, never as a named option.
        if !from_file
            && !token.contains('=')
            && let Some(field) = fields.iter().copied().find(|f| f.long == "SAM_FILES")
        {
            result.push(Argument {
                field,
                raw: token,
                from_file,
            });
            continue;
        }
        let (name, raw) = token.split_once('=').ok_or_else(|| {
            if from_file && fields.iter().any(|f| f.long == "SAM_FILES") {
                format!(
                    "Strange line in OPTIONS_FILE {}: {token}",
                    files.last().map_or("", String::as_str)
                )
            } else if fields.first().is_some_and(|f| alignment_options(&f.tool)) {
                format!("Invalid argument '{token}'.")
            } else {
                format!("Expected NAME=value, got {token:?}")
            }
        })?;
        let raw = if raw.is_empty() && !from_file {
            lines.pop_front().unwrap_or_default()
        } else {
            raw.to_owned()
        };
        if name.eq_ignore_ascii_case("OPTIONS_FILE") {
            let path = fs::canonicalize(&raw)
                .map_err(|e| format!("I/O error loading OPTIONS_FILE={raw}: {e}"))?;
            if !active.insert(path.clone()) {
                return Err(format!("Recursive OPTIONS_FILE {raw}").into());
            }
            let nested = fs::read_to_string(&path)?
                .lines()
                .map(str::to_owned)
                .collect::<std::collections::VecDeque<_>>();
            files.push(raw);
            stack.push((Some(path), nested));
            continue;
        }
        let Some(field) = lookup(fields, name, true) else {
            if from_file {
                continue;
            }
            if fields
                .first()
                .is_some_and(|d| d.tool == "ClusterCrosscheckMetrics")
            {
                return Err(format!("ERROR: Unrecognized option: {name}").into());
            }
            return Err(format!("Unrecognized option: {name}").into());
        };
        if field.tool == "BuildBamIndex" && raw == "null" && field.long == "INPUT" {
            return Err(format!(
                "non-null value must be provided for '{}'.",
                name.to_ascii_uppercase()
            )
            .into());
        }
        if field.tool == "ClusterCrosscheckMetrics" && raw == "null" && field.long == "INPUT" {
            return Err(format!("ERROR: non-null value must be provided for '{name}'.").into());
        }
        if field.tool == "CollectIlluminaBasecallingMetrics" {
            let name = name.to_ascii_uppercase();
            if raw == "null"
                && matches!(
                    field.long.as_str(),
                    "BASECALLS_DIR" | "LANE" | "READ_STRUCTURE"
                )
            {
                return Err(format!("non-null value must be provided for '{name}'.").into());
            }
            if !from_file
                && !field.collection
                && result
                    .iter()
                    .any(|a| !a.from_file && a.field.long == field.long)
            {
                return Err(format!("Option '{name}' cannot be specified more than once.").into());
            }
        }
        if matches!(field.tool.as_str(), "SortSam" | "CleanSam")
            && raw == "null"
            && matches!(field.long.as_str(), "INPUT" | "OUTPUT" | "SORT_ORDER")
        {
            return Err(format!(
                "non-null value must be provided for '{}'.",
                name.to_ascii_uppercase()
            )
            .into());
        }
        if field.tool == TILE_SAMPLE
            && raw == "null"
            && matches!(field.long.as_str(), "INPUT" | "OUTPUT" | "FRACTION")
        {
            return Err(format!("non-null value must be provided for '{name}'.").into());
        }
        if to_fastq(&field.tool)
            && raw == "null"
            && matches!(field.long.as_str(), "INPUT" | "FASTQ")
        {
            return Err(format!("non-null value must be provided for '{name}'.").into());
        }
        if mate_command(&field.tool)
            && raw == "null"
            && matches!(
                field.long.as_str(),
                "OUTPUT" | "METRICS_FILE" | "UMI_METRICS_FILE"
            )
        {
            return Err(format!("non-null value must be provided for '{name}'.").into());
        }
        result.push(Argument {
            field,
            raw,
            from_file,
        });
    }
    Ok(result)
}

// Barclay propagates modern values through OptionSet.asMap(). The first
// invalid scalar depends on the option-map bucket, not the argv position.
// jopt-simple derives each spec key from the sorted names and the optional
// argument bit. No object identity or process-specific hash is involved.
fn alignment_option_order(fields: &[&ArgDef], field: &ArgDef) -> (usize, usize, usize) {
    fn bucket(hash: u32, count: usize) -> usize {
        let slots = (4 * count).div_ceil(3).max(16).next_power_of_two();
        (hash ^ (hash >> 16)) as usize & (slots - 1)
    }
    let mut names: Vec<_> = field
        .aliases
        .iter()
        .chain(std::iter::once(&field.long))
        .map(String::as_str)
        .collect();
    names.sort_unstable_by_key(|s| (s.len() != 1, *s));
    // The recognized-name map also contains the non-option argument spec.
    let n = 1 + fields.iter().map(|f| 1 + f.aliases.len()).sum::<usize>();
    let mut earliest = usize::MAX;
    let mut hash = 1_u32;
    for name in names {
        let h = name
            .encode_utf16()
            .fold(0_u32, |v, c| v.wrapping_mul(31).wrapping_add(u32::from(c)));
        earliest = earliest.min(bucket(h, n));
        hash = hash.wrapping_mul(31).wrapping_add(h);
    }
    (
        bucket(hash ^ u32::from(field.flag), fields.len()),
        earliest,
        fields
            .iter()
            .position(|f| f.long == field.long)
            .unwrap_or(usize::MAX),
    )
}

fn repeated_option(field: &ArgDef) -> String {
    let key = &field.long;
    let label = field
        .aliases
        .first()
        .map_or_else(|| key.clone(), |alias| format!("{alias}/{key}"));
    format!("Illegal argument value: Argument '{label}' cannot be specified more than once.")
}

fn modern_arguments<'a>(
    tool: &str,
    fields: &[&'a ArgDef],
    args: &[String],
    host: Host,
    positional_error: &mut Option<String>,
) -> NativeResult<Vec<Argument<'a>>> {
    let ordered_options = host == Host::Picard && (tool == BCL_SAM || alignment_options(tool));
    let mut tokens = args.to_vec();
    let sam_files = fields.iter().copied().find(|f| f.long == "SAM_FILES");
    let mut loaded = HashSet::new();
    loop {
        let mut values = Vec::new();
        let mut positional = Vec::new();
        let mut implicit = HashSet::new();
        let mut rest = tokens.iter().peekable();
        while let Some(token) = rest.next() {
            if token == "-" && (sam_files.is_some() || ordered_options) {
                positional.push(token);
                continue;
            }
            if token == "--" && (sam_files.is_some() || ordered_options) {
                positional.extend(rest);
                break;
            }
            let Some(name) = token.strip_prefix("--").or_else(|| token.strip_prefix('-')) else {
                positional.push(token);
                continue;
            };
            if name.contains('=') {
                return Err(
                    format!("Can't parse option name containing an embedded '=' ({name})").into(),
                );
            }
            let display = if sam_files.is_some()
                || host == Host::Gatk
                || ((vcf_order_command(tool)
                    || alignment_options(tool)
                    || matches!(
                        tool,
                        BCL_FASTQ | BCL_SAM | "CollectInsertSizeMetrics" | "CollectMultipleMetrics"
                    ))
                    && token.starts_with("--"))
            {
                name
            } else {
                token
            };
            let field = lookup(fields, name, false)
                .ok_or_else(|| format!("{display} is not a recognized option"))?;
            if alignment_options(tool)
                && host == Host::Picard
                && field.flag
                && rest.peek().is_some_and(|v| v.is_empty())
            {
                return Err(format!("joptsimple.OptionArgumentConversionException: Cannot parse argument '' of option {name}").into());
            }
            // A required value may itself look like an option, including --help.
            let raw = if field.flag
                && !rest.peek().is_some_and(|v| {
                    v.eq_ignore_ascii_case("true") || v.eq_ignore_ascii_case("false")
                }) {
                // An implicit Boolean switch contributes no argument value to
                // Barclay. Repeated bare switches therefore still mean true.
                if (sam_files.is_some()
                    || ordered_options
                    || field.tool == TILE_SAMPLE
                    || to_fastq(&field.tool)
                    || mate_command(&field.tool))
                    && !field.special
                {
                    implicit.insert(field.long.as_str());
                    continue;
                }
                String::from("true")
            } else {
                rest.next()
                    .ok_or_else(|| {
                        if host == Host::Gatk || ordered_options {
                            let mut names = field
                                .aliases
                                .iter()
                                .chain(std::iter::once(&field.long))
                                .map(String::as_str)
                                .collect::<Vec<_>>();
                            if ordered_options {
                                // jopt-simple lists one-character options first.
                                names.sort_unstable_by_key(|name| (name.len() != 1, *name));
                            }
                            format!("Option {} requires an argument", names.join("/"))
                        } else if sam_files.is_some() {
                            format!("Option {name} requires an argument")
                        } else {
                            format!("Missing value for {name}")
                        }
                    })?
                    .clone()
            };
            values.push(Argument {
                field,
                raw,
                from_file: false,
            });
        }
        // Handle special flags before validating required arguments and before
        // opening any argument, input or output files.
        for flag in ["help", "version"] {
            let mut found = values.iter().filter(|a| a.field.long == flag);
            if let Some(arg) = found.next() {
                if host == Host::Picard && found.next().is_some() {
                    return Err(format!("Duplicate {flag} option").into());
                }
                if arg.raw.eq_ignore_ascii_case("true") {
                    let mut seen = false;
                    return Ok(values
                        .into_iter()
                        .filter(|v| {
                            if v.field.long == flag {
                                !std::mem::replace(&mut seen, true)
                            } else {
                                flag == "help" && v.field.long == "showHidden"
                            }
                        })
                        .collect());
                }
            }
        }
        let mut prefix = Vec::new();
        for item in values.iter().filter(|a| a.field.long == "arguments_file") {
            if !loaded.insert(item.raw.clone()) {
                continue;
            }
            if ordered_options {
                // Match Barclay loadArgumentsFile. A bare CR ends a comment,
                // and trimming only tests for an empty line. Splitting uses
                // Character.isWhitespace on the original text.
                let data = fs::read(&item.raw)
                    .map_err(|_| format!("I/O error loading arguments file:{}", item.raw))?;
                let text = String::from_utf8_lossy(&data);
                prefix.extend(
                    text.split(['\r', '\n'])
                        .filter(|line| {
                            !line.starts_with('#') && !line.trim_matches(|c| c <= ' ').is_empty()
                        })
                        .flat_map(|line| line.split(argument_whitespace))
                        .filter(|word| !word.is_empty())
                        .map(str::to_owned),
                );
                continue;
            }
            let file = fs::read_to_string(&item.raw).map_err(|e| match host {
                Host::Picard => format!("I/O error loading arguments file:{}: {e}", item.raw),
                Host::Gatk => format!("I/O error loading arguments file:{}", item.raw),
            })?;
            for line in file.lines().filter(|s| !s.starts_with('#')) {
                prefix.extend(line.split_ascii_whitespace().map(str::to_owned));
            }
        }
        if prefix.is_empty() {
            if ordered_options
                || sam_files.is_some()
                || fields.first().is_some_and(|d| {
                    d.tool == TILE_SAMPLE || to_fastq(&d.tool) || mate_command(&d.tool)
                })
            {
                for flag in fields {
                    if implicit.contains(flag.long.as_str())
                        && !values.iter().any(|a| a.field.long == flag.long)
                    {
                        values.push(Argument {
                            field: flag,
                            raw: "true".into(),
                            from_file: false,
                        });
                    }
                }
            }
            if let Some(field) = sam_files {
                values.extend(positional.into_iter().map(|raw| Argument {
                    field,
                    raw: raw.clone(),
                    from_file: false,
                }));
            } else if ordered_options && !positional.is_empty() {
                // Named arguments are converted first. Preserve the original
                // StringJoiner delimiters, including the leading comma.
                let text = positional
                    .iter()
                    .map(|s| s.as_str())
                    .collect::<Vec<_>>()
                    .join("{");
                *positional_error = Some(format!(
                    "Illegal argument value: Positional arguments were provided ',{text}}}' but no positional argument is defined for this tool."
                ));
            } else if !positional.is_empty() {
                if host == Host::Gatk
                    || fields.first().is_some_and(|d| {
                        d.tool == TILE_SAMPLE
                            || to_fastq(&d.tool)
                            || mate_command(&d.tool)
                            || extraction_command(&d.tool)
                            || vcf_order_command(&d.tool)
                            || matches!(
                                d.tool.as_str(),
                                BCL_FASTQ
                                    | BCL_SAM
                                    | "CollectInsertSizeMetrics"
                                    | "CollectMultipleMetrics"
                            )
                    })
                {
                    return Err(format!("Illegal argument value: Positional arguments were provided ',{}}}' but no positional argument is defined for this tool.", positional.iter().map(|s|s.as_str()).collect::<Vec<_>>().join(",")).into());
                }
                return Err(format!("Unexpected positional arguments {positional:?}").into());
            }
            return Ok(values);
        }
        prefix.append(&mut tokens);
        tokens = prefix;
    }
}
impl Options {
    #[cfg(test)]
    fn parse(schema: &ArgSchema, tool: &str, args: &[String]) -> NativeResult<Self> {
        let legacy =
            args.iter().all(|t| !t.starts_with('-')) && args.iter().any(|t| t.contains('='));
        Self::parse_with(schema, tool, args, legacy)
    }
    fn parse_with(
        schema: &ArgSchema,
        tool: &str,
        args: &[String],
        legacy: bool,
    ) -> NativeResult<Self> {
        Self::parse_for(schema, tool, args, legacy, Host::Picard)
    }
    fn parse_for(
        schema: &ArgSchema,
        tool: &str,
        args: &[String],
        legacy: bool,
        host: Host,
    ) -> NativeResult<Self> {
        let fields = schema.tool(tool);
        let mut parsed = Self {
            host,
            legacy,
            ..Self::default()
        };
        if tool == "CollectMultipleMetrics" {
            use rupicard_core::picard::analysis::collect_multiple_metrics::Program;
            parsed.values.insert(
                "PROGRAM".into(),
                Program::DEFAULT.iter().map(ToString::to_string).collect(),
            );
        }
        if tool == ADAPTER_COMMAND {
            parsed.values.insert(
                "ADAPTERS".into(),
                MarkIlluminaAdapters::DEFAULTS
                    .into_iter()
                    .map(|v| v.name().to_owned())
                    .collect(),
            );
        }
        if tool == BCL_SAM {
            parsed.values.insert(
                "ADAPTERS_TO_CHECK".into(),
                ["INDEXED", "DUAL_INDEXED", "NEXTERA_V2", "FLUIDIGM"]
                    .map(str::to_owned)
                    .into(),
            );
        }
        if tool == SAM_ERROR {
            parsed.values.insert(
                "ERROR_METRICS".into(),
                DEFAULT_DIRECTIVES.map(str::to_owned).into(),
            );
        }
        if tool == "CollectAlignmentSummaryMetrics" {
            let adapters = DEFAULT_ADAPTER_SEQUENCE.read().unwrap();
            let values = adapters
                .as_deref()
                .unwrap_or_default()
                .iter()
                .flatten()
                .map(|s| s.to_string_lossy())
                .collect();
            parsed.values.insert("ADAPTER_SEQUENCE".into(), values);
            let expected = DEFAULT_EXPECTED_ORIENTATIONS.read().unwrap();
            parsed.values.insert(
                "EXPECTED_PAIR_ORIENTATIONS".into(),
                expected
                    .iter()
                    .flatten()
                    .map(|o| o.name().to_owned())
                    .collect(),
            );
        }
        if matches!(
            tool,
            "CollectInsertSizeMetrics"
                | "CollectMultipleMetrics"
                | "CollectAlignmentSummaryMetrics"
                | "CollectGcBiasMetrics"
                | "CollectRrbsMetrics"
                | "CollectRnaSeqMetrics"
                | "CollectHsMetrics"
                | "CollectTargetedPcrMetrics"
        ) {
            parsed
                .values
                .insert("METRIC_ACCUMULATION_LEVEL".into(), vec!["ALL_READS".into()]);
        }
        if wgs_command(tool) || panel_command(tool) {
            parsed.values.insert(
                "ALLELE_FRACTION".into(),
                CollectWgsMetrics::DEFAULT_ALLELE_FRACTIONS
                    .into_iter()
                    .map(native_double_text)
                    .collect(),
            );
        }
        // Both parsers append to the annotation defaults until an explicit null.
        if tool == "MergeBamAlignment" {
            let defaults =
                rupicard_core::picard::sam::merge_bam_alignment::MergeBamAlignment::default();
            for (key, values) in [
                ("ATTRIBUTES_TO_REVERSE", defaults.reverse),
                ("ATTRIBUTES_TO_REVERSE_COMPLEMENT", defaults.revcomp),
                ("MATCHING_DICTIONARY_TAGS", defaults.matching_tags),
            ] {
                parsed.values.insert(key.into(), values);
            }
        }
        if tool == "RevertSam" {
            use rupicard_core::picard::sam::revert_sam::RevertSam;
            for (key, defaults) in [
                ("ATTRIBUTE_TO_CLEAR", RevertSam::CLEAR),
                ("ATTRIBUTE_TO_REVERSE", RevertSam::REVERSE),
                ("ATTRIBUTE_TO_REVERSE_COMPLEMENT", RevertSam::COMPLEMENT),
            ] {
                parsed.values.insert(
                    key.to_owned(),
                    defaults.iter().map(|s| s.to_string()).collect(),
                );
            }
        }
        if tool == "LiftoverVcf" {
            for (key, defaults) in [
                ("TAGS_TO_REVERSE", LiftoverUtils::DEFAULT_TAGS_TO_REVERSE),
                ("TAGS_TO_DROP", LiftoverUtils::DEFAULT_TAGS_TO_DROP),
            ] {
                parsed.values.insert(
                    key.to_owned(),
                    defaults.iter().map(|s| s.to_string()).collect(),
                );
            }
        }
        if tool == "FindMendelianViolations" {
            for (key, defaults) in FindMendelianViolations::CHROMOSOMES {
                parsed.values.insert(
                    key.to_owned(),
                    defaults.iter().map(|s| s.to_string()).collect(),
                );
            }
        }
        let mut unexpanded = Vec::new();
        let mut positional_error = None;
        let mut duplicate = None;
        let arguments = if legacy {
            legacy_arguments(&fields, args, &mut parsed.options_files)?
        } else {
            let mut values = modern_arguments(tool, &fields, args, host, &mut positional_error)?;
            if tool == BCL_SAM || (host == Host::Picard && alignment_options(tool)) {
                // Stable grouping preserves occurrence order for collections.
                if alignment_options(tool) {
                    values.sort_by_cached_key(|v| alignment_option_order(&fields, v.field));
                } else {
                    values
                        .sort_by_cached_key(|v| fields.iter().position(|f| f.long == v.field.long));
                }
                // If any occurrence loads a list, Barclay prints every original
                // value for that option, including nulls and mixed literals.
                for group in values.chunk_by(|a, b| a.field.long == b.field.long) {
                    // Barclay checks the number of explicit scalar values
                    // before converting the first one, in declaration order.
                    let field = group[0].field;
                    if host == Host::Picard
                        && group.len() > 1
                        && !field.collection
                        && duplicate.is_none()
                    {
                        duplicate = Some(&field.long);
                    }
                    if tool == BCL_SAM && group.iter().any(|arg| expands_list(arg.field, &arg.raw))
                    {
                        let raw = group.iter().map(|arg| arg.raw.clone()).collect();
                        unexpanded.push((group[0].field.long.clone(), raw));
                    }
                }
            }
            values
        };
        let mut explicit = HashSet::new();
        for Argument {
            field,
            raw,
            from_file,
        } in arguments
        {
            let key = &field.long;
            if duplicate == Some(key) {
                return Err(repeated_option(field).into());
            }
            if tool == "CheckIlluminaDirectory" {
                let label = if legacy {
                    args.iter()
                        .filter_map(|s| s.split_once('='))
                        .map(|(k, _)| k)
                        .rfind(|k| {
                            key.eq_ignore_ascii_case(k)
                                || field.aliases.iter().any(|x| x.eq_ignore_ascii_case(k))
                        })
                        .unwrap_or(key)
                } else {
                    key
                };
                if !field.collection && legacy && explicit.contains(key) {
                    return Err(
                        format!("Option '{label}' cannot be specified more than once.").into(),
                    );
                }
                if raw == "null" && !field.collection {
                    if matches!(key.as_str(), "FAKE_FILES" | "LINK_LOCS") {
                        explicit.insert(key);
                        parsed.values.remove(key);
                        parsed.supplied.insert(key.clone(), vec![raw]);
                        continue;
                    }
                    if legacy && matches!(key.as_str(), "BASECALLS_DIR" | "READ_STRUCTURE") {
                        return Err(
                            format!("non-null value must be provided for '{label}'.").into()
                        );
                    }
                }
            }
            if tool == "ClusterCrosscheckMetrics" && key == "LOD_THRESHOLD" {
                if raw == "null" {
                    return Err(if legacy { "java.lang.IllegalArgumentException: Can not set double field picard.fingerprint.ClusterCrosscheckMetrics.LOD_THRESHOLD to null value" } else { "Illegal argument value: Argument 'LOD/LOD_THRESHOLD' is not a nullable argument type." }.into());
                }
                if parse_native_double(&raw).is_err() {
                    return Err(if legacy {format!("ERROR: Problem constructing Double from the string '{raw}'.")}else{ format!("Argument LOD_THRESHOLD has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'.") }.into());
                }
            }
            if tool == "CollectIlluminaLaneMetrics" && legacy && !field.collection {
                let label = args
                    .iter()
                    .filter_map(|s| s.split_once('='))
                    .map(|(k, _)| k)
                    .rfind(|k| {
                        key.eq_ignore_ascii_case(k)
                            || field.aliases.iter().any(|x| x.eq_ignore_ascii_case(k))
                    })
                    .unwrap_or(key);
                if explicit.contains(key) {
                    return Err(
                        format!("Option '{label}' cannot be specified more than once.").into(),
                    );
                }
                if raw == "null"
                    && matches!(
                        key.as_str(),
                        "RUN_DIRECTORY" | "OUTPUT_PREFIX" | "OUTPUT_DIRECTORY"
                    )
                {
                    return Err(format!("non-null value must be provided for '{label}'.").into());
                }
            }
            if tool == ADAPTER_COMMAND {
                let label = if legacy {
                    args.iter()
                        .filter_map(|s| s.split_once('='))
                        .map(|(k, _)| k)
                        .rfind(|k| {
                            key.eq_ignore_ascii_case(k)
                                || field.aliases.iter().any(|x| x.eq_ignore_ascii_case(k))
                        })
                        .unwrap_or(key)
                } else {
                    key
                };
                if !field.collection && legacy && explicit.contains(key) {
                    return Err(
                        format!("Option '{label}' cannot be specified more than once.").into(),
                    );
                }
                if raw == "null" && !field.collection {
                    if matches!(
                        key.as_str(),
                        "PAIRED_RUN" | "FIVE_PRIME_ADAPTER" | "THREE_PRIME_ADAPTER" | "OUTPUT"
                    ) {
                        explicit.insert(key);
                        parsed.values.remove(key);
                        parsed
                            .supplied
                            .insert(key.clone(), if legacy { vec![raw] } else { Vec::new() });
                        continue;
                    }
                    if legacy && matches!(key.as_str(), "INPUT" | "METRICS") {
                        return Err(
                            format!("non-null value must be provided for '{label}'.").into()
                        );
                    }
                    if matches!(
                        key.as_str(),
                        "MIN_MATCH_BASES_SE"
                            | "MIN_MATCH_BASES_PE"
                            | "MAX_ERROR_RATE_SE"
                            | "MAX_ERROR_RATE_PE"
                            | "ADAPTER_TRUNCATION_LENGTH"
                            | "PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN"
                            | "NUM_ADAPTERS_TO_KEEP"
                    ) {
                        if !legacy {
                            return Err(mate_null_error(field, false).into());
                        }
                        let t = if field.java_type == "java.lang.Integer" {
                            "int"
                        } else {
                            "double"
                        };
                        return Err(format!("java.lang.IllegalArgumentException: Can not set {t} field picard.illumina.MarkIlluminaAdapters.{key} to null value").into());
                    }
                } else if field.java_type == "java.lang.Double" {
                    parse_native_double(&raw)
                        .map_err(|_| mate_number_error(key, "Double", &raw, legacy))?;
                }
            }
            if matches!(tool, EXTRACT_COMMAND | BCL_FASTQ | BCL_SAM) {
                let alias = field.aliases.first().map_or(key.as_str(), String::as_str);
                let label = if legacy {
                    args.iter()
                        .filter_map(|s| s.split_once('='))
                        .map(|(name, _)| name)
                        .rfind(|k| key.eq_ignore_ascii_case(k) || alias.eq_ignore_ascii_case(k))
                        .unwrap_or(key)
                } else {
                    key
                };
                if legacy && !field.collection && explicit.contains(key) {
                    return Err(
                        format!("Option '{label}' cannot be specified more than once.").into(),
                    );
                }
                if !legacy && matches!(tool, BCL_FASTQ | BCL_SAM) && key == "LANE" && raw == "null"
                {
                    return Err(r#"Non "null" value must be provided for 'L/LANE'"#.into());
                }
                if raw == "null" && !field.collection {
                    if tool == BCL_FASTQ {
                        let required = matches!(
                            key.as_str(),
                            "OUTPUT_PREFIX"
                                | "MULTIPLEX_PARAMS"
                                | "RUN_BARCODE"
                                | "READ_STRUCTURE"
                                | "BASECALLS_DIR"
                        );
                        if legacy && required {
                            return Err(
                                format!("non-null value must be provided for '{label}'.").into()
                            );
                        }
                        if required
                            || matches!(
                                key.as_str(),
                                "NUM_PROCESSORS"
                                    | "READ_NAME_FORMAT"
                                    | "SORT"
                                    | "MATCH_BARCODES_INLINE"
                                    | "FORCE_GC"
                                    | "MIN_TRIMMED_LENGTH"
                                    | "MAX_RECORDS_IN_RAM"
                            )
                        {
                            explicit.insert(key);
                            parsed.values.remove(key);
                            parsed
                                .supplied
                                .insert(key.clone(), if legacy { vec![raw] } else { vec![] });
                            continue;
                        }
                        if legacy && key == "CREATE_MD5_FILE" {
                            return Err("java.lang.IllegalArgumentException: Can not set boolean field picard.cmdline.CommandLineProgram.CREATE_MD5_FILE to null value".into());
                        }
                    }
                    if tool == BCL_SAM {
                        let required = matches!(
                            key.as_str(),
                            "RUN_BARCODE"
                                | "SEQUENCING_CENTER"
                                | "OUTPUT"
                                | "SAMPLE_ALIAS"
                                | "LIBRARY_PARAMS"
                                | "BARCODE_PARAMS"
                        );
                        if legacy && required {
                            return Err(
                                format!("non-null value must be provided for '{label}'.").into()
                            );
                        }
                        if required
                            || matches!(
                                key.as_str(),
                                "BARCODE_POPULATION_STRATEGY"
                                    | "NUM_PROCESSORS"
                                    | "SORT"
                                    | "MATCH_BARCODES_INLINE"
                            )
                        {
                            explicit.insert(key);
                            parsed.values.remove(key);
                            parsed
                                .supplied
                                .insert(key.clone(), if legacy { vec![raw] } else { vec![] });
                            continue;
                        }
                    }
                    if legacy && key == "BARCODE_FILE" {
                        return Err(
                            format!("non-null value must be provided for '{label}'.").into()
                        );
                    }
                    if matches!(key.as_str(), "BASECALLS_DIR" | "READ_STRUCTURE") {
                        if legacy {
                            return Err(
                                format!("non-null value must be provided for '{label}'.").into()
                            );
                        }
                        return Err(format!(
                            r#"Non "null" value must be provided for '{alias}/{key}'"#
                        )
                        .into());
                    }
                    let export_primitive = matches!(tool, BCL_FASTQ | BCL_SAM)
                        && matches!(
                            key.as_str(),
                            "INCLUDE_BC_IN_RG_TAG"
                                | "APPLY_EAMSS_FILTER"
                                | "INCLUDE_NON_PF_READS"
                                | "IGNORE_UNEXPECTED_BARCODES"
                                | "INCLUDE_BARCODE_QUALITY"
                                | "MAX_READS_IN_RAM_PER_TILE"
                        );
                    if export_primitive
                        || matches!(
                            key.as_str(),
                            "NUM_PROCESSORS"
                                | "MINIMUM_QUALITY"
                                | "MAX_MISMATCHES"
                                | "MIN_MISMATCH_DELTA"
                                | "MAX_NO_CALLS"
                                | "MINIMUM_BASE_QUALITY"
                                | "COMPRESS_OUTPUTS"
                        )
                    {
                        if !legacy {
                            let name = if alias == key {
                                key.clone()
                            } else {
                                format!("{alias}/{key}")
                            };
                            return Err(format!("Illegal argument value: Argument '{name}' is not a nullable argument type.").into());
                        }
                        let kind = if field.flag { "boolean" } else { "int" };
                        let owner = if export_primitive || key == "NUM_PROCESSORS" {
                            tool
                        } else {
                            "ExtractBarcodesProgram"
                        };
                        return Err(format!("java.lang.IllegalArgumentException: Can not set {kind} field picard.illumina.{owner}.{key} to null value").into());
                    }
                    if key == "DISTANCE_MODE" {
                        parsed
                            .supplied
                            .insert(key.clone(), if legacy { vec![raw] } else { vec![] });
                        continue;
                    }
                }
                if key == "DISTANCE_MODE" && !DistanceMetric::VALUES.iter().any(|m| m.name() == raw)
                {
                    let problem = format!("'{raw}' is not a valid value for DistanceMetric.");
                    if legacy {
                        return Err(problem.into());
                    }
                    let allowed = DistanceMetric::VALUES
                        .iter()
                        .map(|m| format!("{} ({})", m.name(), m.get_help_doc()))
                        .collect::<Vec<_>>()
                        .join("\n");
                    return Err(format!("Argument DISTANCE_MODE has a bad value: {raw}. {problem} Allowed values are {allowed}").into());
                }
            }
            if tool == HISEQ_COMMAND {
                let label = if legacy {
                    args.iter()
                        .filter_map(|s| s.split_once('='))
                        .map(|(k, _)| k)
                        .rfind(|k| {
                            key.eq_ignore_ascii_case(k)
                                || field.aliases.iter().any(|x| x.eq_ignore_ascii_case(k))
                        })
                        .unwrap_or(key)
                } else {
                    key
                };
                if !field.collection && legacy && explicit.contains(key) {
                    return Err(
                        format!("Option '{label}' cannot be specified more than once.").into(),
                    );
                }
                if raw == "null" {
                    if legacy && matches!(key.as_str(), "BASECALLS_DIR" | "LANE" | "OUTPUT") {
                        return Err(
                            format!("non-null value must be provided for '{label}'.").into()
                        );
                    }
                    if matches!(
                        key.as_str(),
                        "PROB_EXPLICIT_READS" | "NUM_PROCESSORS" | "N_CYCLES"
                    ) {
                        if !legacy {
                            if let Some(alias) = field.aliases.first() {
                                return Err(format!("Illegal argument value: Argument '{alias}/{key}' is not a nullable argument type.").into());
                            }
                            return Err(mate_null_error(field, false).into());
                        }
                        let t = if field.java_type == "java.lang.Integer" {
                            "int"
                        } else {
                            "double"
                        };
                        return Err(format!("java.lang.IllegalArgumentException: Can not set {t} field picard.illumina.quality.CollectHiSeqXPfFailMetrics.{key} to null value").into());
                    }
                } else if field.java_type == "java.lang.Double" {
                    parse_native_double(&raw)
                        .map_err(|_| mate_number_error(key, "Double", &raw, legacy))?;
                }
            }
            if tool == SAM_ERROR && raw != "null" {
                match field.java_type.as_str() {
                    "java.lang.Double" => {
                        parse_native_double(&raw)
                            .map_err(|_| mate_number_error(key, "Double", &raw, legacy))?;
                    }
                    "java.lang.Long" => {
                        raw.parse::<i64>()
                            .map_err(|_| mate_number_error(key, "Long", &raw, legacy))?;
                    }
                    _ => {}
                }
            }
            if !field.collection {
                if explicit.contains(key) {
                    if (host == Host::Gatk && !legacy)
                        || alignment_options(tool)
                        || vcf_order_command(tool)
                        || matches!(tool, "CollectInsertSizeMetrics" | "CollectMultipleMetrics")
                        || matches!(
                            tool,
                            "CompareSAMs"
                                | TILE_SAMPLE
                                | "MergeBamAlignment"
                                | "CollectIlluminaLaneMetrics"
                                | "CheckIlluminaDirectory"
                                | ADAPTER_COMMAND
                                | EXTRACT_COMMAND
                                | BCL_FASTQ
                                | BCL_SAM
                                | HISEQ_COMMAND
                                | SAM_ERROR
                        )
                        || extraction_command(tool)
                        || (tool == "CollectIlluminaBasecallingMetrics" && !legacy)
                        || to_fastq(tool)
                        || mate_command(tool)
                    {
                        if legacy {
                            if alignment_options(tool) {
                                let label = args
                                    .iter()
                                    .filter_map(|a| a.split_once('='))
                                    .filter(|(name, _)| {
                                        key.eq_ignore_ascii_case(name)
                                            || field
                                                .aliases
                                                .iter()
                                                .any(|a| a.eq_ignore_ascii_case(name))
                                    })
                                    .nth(1)
                                    .map_or(key.as_str(), |(name, _)| name)
                                    .to_ascii_uppercase();
                                return Err(format!(
                                    "Option '{label}' cannot be specified more than once."
                                )
                                .into());
                            }
                            let key = if tool == SAM_ERROR || vcf_order_command(tool) {
                                args.iter()
                                    .filter_map(|s| s.split_once('='))
                                    .map(|(k, _)| k)
                                    .rfind(|k| {
                                        key.eq_ignore_ascii_case(k)
                                            || field
                                                .aliases
                                                .iter()
                                                .any(|x| x.eq_ignore_ascii_case(k))
                                    })
                                    .unwrap_or(key)
                            } else {
                                key.as_str()
                            };
                            return Err(format!(
                                "Option '{key}' cannot be specified more than once."
                            )
                            .into());
                        }
                        return Err(repeated_option(field).into());
                    }
                    return Err(format!("{key} may only be specified once").into());
                }
                if !from_file {
                    explicit.insert(key);
                }
                parsed.values.remove(key);
                parsed.supplied.remove(key);
            }
            if tool == SAM_ERROR && legacy && raw == "null" {
                let primitive = match key.as_str() {
                    "MIN_BASE_Q"
                    | "MIN_MAPPING_Q"
                    | "PRIOR_Q"
                    | "LONG_HOMOPOLYMER"
                    | "LOCATION_BIN_SIZE"
                    | "PROGRESS_STEP_INTERVAL" => Some("int"),
                    "PROBABILITY" => Some("double"),
                    "MAX_LOCI" => Some("long"),
                    "INTERVAL_ITERATOR" => Some("boolean"),
                    _ => None,
                };
                if let Some(ty) = primitive {
                    return Err(format!("java.lang.IllegalArgumentException: Can not set {ty} field picard.sam.SamErrorMetric.CollectSamErrorMetrics.{key} to null value").into());
                }
            }
            if raw == "null"
                && tool == "BamToBfq"
                && (key == "READ_CHUNK_SIZE" || (legacy && key == "INCLUDE_NON_PF_READS"))
            {
                parsed.supplied.insert(key.clone(), vec![raw]);
                continue;
            }
            if raw == "null"
                && tool == "CollectIlluminaBasecallingMetrics"
                && !legacy
                && !field.has_default
            {
                parsed.supplied.insert(key.clone(), Vec::new());
                continue;
            }
            if raw == "null" && tool == "DownsampleSam" && key == "RANDOM_SEED" {
                parsed
                    .supplied
                    .insert(key.clone(), if legacy { vec![raw] } else { vec![] });
                continue;
            }
            if raw == "null" && tool == "CheckDuplicateMarking" && key == "MODE" {
                parsed.values.remove(key);
                parsed.supplied.insert(key.clone(), vec![raw]);
                continue;
            }
            if host == Host::Gatk && !legacy {
                match key.as_str() {
                    "COMPRESSION_LEVEL" if raw == "null" => {
                        return Err(mate_null_error(field, false).into());
                    }
                    "VERBOSITY" | "VALIDATION_STRINGENCY" if raw != "null" => {
                        check_mate_value(field, &raw, false).map_err(|e| format!("{e} "))?;
                    }
                    _ => {}
                }
            }
            if alignment_options(tool)
                && (host == Host::Picard
                    || (matches!(tool, "SortSam" | "CleanSam" | "BuildBamIndex")
                        && key == "VERBOSITY"))
            {
                // These fields are boxed in CommandLineProgram. Java applies their
                // defaults or unboxes them only after preparing the temp directory.
                // These tools also receive a nullable log level through GATK;
                // writer, progress, or index-completion logging determines the failure point.
                if raw == "null" {
                    if matches!(
                        key.as_str(),
                        "MAX_RECORDS_IN_RAM"
                            | "CREATE_INDEX"
                            | "QUIET"
                            | "USE_JDK_DEFLATER"
                            | "USE_JDK_INFLATER"
                            | "VALIDATION_STRINGENCY"
                            | "VERBOSITY"
                    ) || (matches!(tool, "SortSam" | "CleanSam" | "BuildBamIndex")
                        && matches!(key.as_str(), "INPUT" | "OUTPUT" | "SORT_ORDER"))
                    {
                        parsed
                            .supplied
                            .insert(key.clone(), if legacy { vec![raw] } else { Vec::new() });
                        continue;
                    }
                    if matches!(key.as_str(), "CREATE_MD5_FILE" | "COMPRESSION_LEVEL") {
                        return Err(mate_null_error(field, legacy).into());
                    }
                } else if matches!(tool, "SortSam" | "CleanSam" | "BuildBamIndex")
                    && matches!(key.as_str(), "VALIDATION_STRINGENCY" | "VERBOSITY")
                {
                    check_mate_value(field, &raw, legacy)?;
                }
            }
            let raw = if tool == MARK_DUPLICATES
                && key == "MAX_OPTICAL_DUPLICATE_SET_SIZE"
                && raw != "null"
            {
                parse_native_long(&raw)
                    .ok_or_else(|| mate_number_error(key, "Long", &raw, legacy))?
                    .to_string()
            } else {
                raw
            };
            if (mate_command(tool) || tool == TILE_SAMPLE || to_fastq(tool)) && !field.collection {
                if raw == "null" {
                    // A missing option and a supplied Java null produce different
                    // command lines, and nullable defaults must stay disabled.
                    let nullable = to_fastq(tool)
                        && matches!(
                            key.as_str(),
                            "RG_TAG" | "COMPRESS_OUTPUTS_PER_RG" | "COMPRESS_OUTPUTS_PER_TAG_GROUP"
                        )
                        || !field.flag
                            && (!field.has_default
                                || matches!(
                                    key.as_str(),
                                    "PROGRAM_RECORD_ID"
                                        | "PROGRAM_GROUP_NAME"
                                        | "READ_NAME_REGEX"
                                        | "UMI_TAG_NAME"
                                        | "DUPLICATE_SCORING_STRATEGY"
                                        | "TAGGING_POLICY"
                                        | "FLOW_DUP_STRATEGY"
                                        | "MAX_RECORDS_IN_RAM"
                                        | "VERBOSITY"
                                        | "VALIDATION_STRINGENCY"
                                ));
                    if !nullable {
                        return Err(mate_null_error(field, legacy).into());
                    }
                    parsed
                        .supplied
                        .insert(key.clone(), if legacy { vec![raw] } else { vec![] });
                    continue;
                }
                check_mate_value(field, &raw, legacy)?;
            }
            if tool == "MergeBamAlignment"
                && raw == "null"
                && matches!(key.as_str(), "ADD_MATE_CIGAR" | "PAIRED_RUN")
            {
                parsed.values.remove(key);
                parsed.supplied.insert(key.clone(), vec![]);
                continue;
            }
            if matches!(
                tool,
                "CrosscheckFingerprints" | "CrosscheckReadGroupFingerprints"
            ) {
                let primitive = match key.as_str() {
                    "NUM_THREADS"
                    | "EXIT_CODE_WHEN_MISMATCH"
                    | "EXIT_CODE_WHEN_NO_VALID_CHECKS" => Some("int"),
                    "LOD_THRESHOLD"
                    | "GENOTYPING_ERROR_RATE"
                    | "LOSS_OF_HET_RATE"
                    | "MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK" => Some("double"),
                    "REQUIRE_INDEX_FILES"
                    | "CALCULATE_TUMOR_AWARE_RESULTS"
                    | "ALLOW_DUPLICATE_READS"
                    | "OUTPUT_ERRORS_ONLY"
                    | "EXPECT_ALL_GROUPS_TO_MATCH"
                    | "TEST_INPUT_READABILITY"
                    | "CROSSCHECK_SAMPLES"
                    | "CROSSCHECK_LIBRARIES"
                    | "EXPECT_ALL_READ_GROUPS_TO_MATCH" => Some("boolean"),
                    _ => None,
                };
                if raw == "null" && matches!(key.as_str(), "CROSSCHECK_BY" | "CROSSCHECK_MODE") {
                    parsed
                        .supplied
                        .insert(key.clone(), if legacy { vec![raw] } else { Vec::new() });
                    continue;
                }
                if let Some(kind) = primitive {
                    if raw == "null" {
                        if !legacy {
                            return Err(format!("Illegal argument value: Argument '{key}' is not a nullable argument type.").into());
                        }
                        let owner = if matches!(
                            key.as_str(),
                            "CROSSCHECK_SAMPLES"
                                | "CROSSCHECK_LIBRARIES"
                                | "EXPECT_ALL_READ_GROUPS_TO_MATCH"
                        ) {
                            "CrosscheckReadGroupFingerprints"
                        } else {
                            "CrosscheckFingerprints"
                        };
                        return Err(format!("java.lang.IllegalArgumentException: Can not set {kind} field picard.fingerprint.{owner}.{key} to null value").into());
                    }
                    if kind == "double" {
                        parse_native_double(&raw)
                            .map_err(|_| mate_number_error(key, "Double", &raw, legacy))?;
                    }
                    if kind == "int" {
                        raw.parse::<i32>()
                            .map_err(|_| mate_number_error(key, "Integer", &raw, legacy))?;
                    }
                }
            }
            if tool == "CalculateFingerprintMetrics" {
                if raw == "null" && key == "CALCULATE_BY" {
                    parsed
                        .supplied
                        .insert(key.clone(), if legacy { vec![raw] } else { vec![] });
                    continue;
                }
                if raw == "null"
                    && matches!(
                        key.as_str(),
                        "GENOTYPE_LOD_THRESHOLD" | "NUMBER_OF_SAMPLING" | "TEST_INPUT_READABILITY"
                    )
                {
                    if !legacy {
                        return Err(format!("Illegal argument value: Argument '{key}' is not a nullable argument type.").into());
                    }
                    let kind = match key.as_str() {
                        "GENOTYPE_LOD_THRESHOLD" => "double",
                        "NUMBER_OF_SAMPLING" => "int",
                        _ => "boolean",
                    };
                    return Err(format!("java.lang.IllegalArgumentException: Can not set {kind} field picard.fingerprint.{tool}.{key} to null value").into());
                }
                if key == "GENOTYPE_LOD_THRESHOLD" {
                    parse_native_double(&raw)
                        .map_err(|_| mate_number_error(key, "Double", &raw, legacy))?;
                }
                if key == "NUMBER_OF_SAMPLING" {
                    raw.parse::<i32>()
                        .map_err(|_| mate_number_error(key, "Integer", &raw, legacy))?;
                }
            }
            if extraction_command(tool) {
                let primitive = match key.as_str() {
                    "CONTAMINATION" => Some("double"),
                    "LOCUS_MAX_READS" => Some("int"),
                    "TEST_INPUT_READABILITY"
                    | "EXTRACT_CONTAMINATED"
                    | "EXTRACT_CONTAMINATION"
                    | "EXTRACT_NON_REPRESENTATIVES_TOO" => Some("boolean"),
                    _ => None,
                };
                if let Some(kind) = primitive
                    && raw == "null"
                {
                    if !legacy {
                        let label = field
                            .aliases
                            .first()
                            .map_or_else(|| key.clone(), |a| format!("{a}/{key}"));
                        return Err(format!("Illegal argument value: Argument '{label}' is not a nullable argument type.").into());
                    }
                    return Err(format!("java.lang.IllegalArgumentException: Can not set {kind} field picard.fingerprint.{tool}.{key} to null value").into());
                }
                if key == "CONTAMINATION" {
                    let value = parse_native_double(&raw)
                        .map_err(|_| mate_number_error(key, "Double", &raw, legacy))?;
                    // Barclay uses two ordered comparisons. NaN is checked by
                    // the contamination model, not the range validator.
                    if !legacy && !value.is_nan() && !(0.0..=1.0).contains(&value) {
                        return Err(format!(
                            "Argument CONTAMINATION has a bad value: {}. allowed range [0.0, 1.0].",
                            native_double_text(value)
                        )
                        .into());
                    }
                }
            }
            if tool == "BaitDesigner"
                && raw == "null"
                && matches!(key.as_str(), "LEFT_PRIMER" | "RIGHT_PRIMER")
            {
                parsed.values.remove(key);
                parsed
                    .supplied
                    .insert(key.clone(), if legacy { vec![raw] } else { Vec::new() });
                continue;
            }
            if raw == "null" && key != "SAM_FILES" {
                if vcf_order_command(tool)
                    && matches!(key.as_str(), "CREATE_INDEX" | "MAX_RECORDS_IN_RAM")
                {
                    parsed.values.remove(key);
                    parsed
                        .supplied
                        .insert(key.clone(), if legacy { vec![raw] } else { Vec::new() });
                    continue;
                }
                if standalone_metrics(tool) && matches!(key.as_str(), "INPUT" | "OUTPUT") {
                    if legacy {
                        let label = args
                            .iter()
                            .filter_map(|s| s.split_once('='))
                            .map(|(k, _)| k)
                            .rfind(|k| {
                                k.eq_ignore_ascii_case(key)
                                    || field
                                        .aliases
                                        .iter()
                                        .any(|alias| alias.eq_ignore_ascii_case(k))
                            })
                            .unwrap_or(key);
                        return Err(
                            format!("non-null value must be provided for '{label}'.").into()
                        );
                    }
                    parsed.supplied.insert(key.clone(), Vec::new());
                    continue;
                }
                if (tool == "CollectInsertSizeMetrics"
                    && matches!(key.as_str(), "INCLUDE_DUPLICATES" | "ASSUME_SORTED"))
                    || (tool == "CollectMultipleMetrics"
                        && matches!(
                            key.as_str(),
                            "STOP_AFTER"
                                | "INCLUDE_UNPAIRED"
                                | "ASSUME_SORTED"
                                | "DO_NOT_CREATE_PLOTS"
                        ))
                {
                    let owner = if tool == "CollectInsertSizeMetrics" && key == "ASSUME_SORTED" {
                        "SinglePassSamProgram"
                    } else {
                        tool
                    };
                    let kind = if key == "STOP_AFTER" {
                        "int"
                    } else {
                        "boolean"
                    };
                    if legacy {
                        return Err(format!("java.lang.IllegalArgumentException: Can not set {kind} field picard.analysis.{owner}.{key} to null value").into());
                    }
                    return Err(format!(
                        "Illegal argument value: Argument '{key}' is not a nullable argument type."
                    )
                    .into());
                }
                if (tool == "CollectDuplicateMetrics" && key == "STOP_AFTER")
                    || standalone_metrics(tool)
                        && matches!(
                            key.as_str(),
                            "DEVIATIONS" | "MINIMUM_PCT" | "STOP_AFTER" | "MAX_INSERT_SIZE"
                        )
                {
                    let (owner, kind) = match key.as_str() {
                        "DEVIATIONS" => (tool, "double"),
                        "MINIMUM_PCT" => (tool, "float"),
                        "MAX_INSERT_SIZE" => (tool, "int"),
                        _ => ("SinglePassSamProgram", "long"),
                    };
                    if legacy {
                        return Err(format!("java.lang.IllegalArgumentException: Can not set {kind} field picard.analysis.{owner}.{key} to null value").into());
                    }
                    let label = if key == "MINIMUM_PCT" {
                        "M/MINIMUM_PCT"
                    } else {
                        key
                    };
                    return Err(format!("Illegal argument value: Argument '{label}' is not a nullable argument type.").into());
                }
                if tool == "ValidateSamFile"
                    && matches!(
                        key.as_str(),
                        "INPUT" | "MODE" | "MAX_OUTPUT" | "INDEX_VALIDATION_STRINGENCY"
                    )
                {
                    if legacy && key == "INPUT" {
                        let label = args
                            .iter()
                            .filter_map(|s| s.split_once('='))
                            .map(|(k, _)| k)
                            .rfind(|k| {
                                k.eq_ignore_ascii_case("I") || k.eq_ignore_ascii_case("INPUT")
                            })
                            .unwrap_or("INPUT");
                        return Err(
                            format!("non-null value must be provided for '{label}'.").into()
                        );
                    }
                    parsed.values.remove(key);
                    parsed
                        .supplied
                        .insert(key.clone(), if legacy { vec![raw] } else { vec![] });
                    continue;
                }
                if field.collection {
                    if !legacy && key == "INPUT" {
                        if mate_command(tool) {
                            return Err(r#"Non "null" value must be provided for 'I/INPUT'"#.into());
                        }
                        return Err("Non-null value required for INPUT".into());
                    }
                    parsed.values.remove(key);
                    parsed.supplied.insert(key.clone(), Vec::new());
                } else if tool == BCL_SAM
                    && matches!(
                        key.as_str(),
                        "PLATFORM" | "MOLECULAR_INDEX_TAG" | "MOLECULAR_INDEX_BASE_QUALITY_TAG"
                    )
                {
                    parsed.values.remove(key);
                    parsed
                        .supplied
                        .insert(key.clone(), if legacy { vec![raw] } else { vec![] });
                } else if field.has_default {
                    if tool == "CompareSAMs"
                        && (key.starts_with("LENIENT_")
                            || key == "COMPARE_MQ"
                            || key == "LOW_MQ_THRESHOLD")
                    {
                        if !legacy {
                            return Err(format!("Illegal argument value: Argument '{key}' is not a nullable argument type.").into());
                        }
                        let kind = if field.flag { "boolean" } else { "int" };
                        return Err(format!("java.lang.IllegalArgumentException: Can not set {kind} field picard.sam.util.SAMComparisonArgumentCollection.{key} to null value").into());
                    }
                    return Err(format!("Non-null value required for {key}").into());
                } else if legacy {
                    parsed.supplied.insert(key.clone(), vec![raw]);
                } else if host == Host::Gatk {
                    parsed.supplied.insert(key.clone(), Vec::new());
                }
                continue;
            }
            // BufferedReader handles bare CR, and String.trim only removes
            // characters through U+0020. Convert rows after this step.
            if !legacy && tool == BCL_SAM && expands_list(field, &raw) {
                let contents =
                    fs::read(&raw).map_err(|_| format!("I/O error loading list file:{raw}"))?;
                for line in String::from_utf8_lossy(&contents)
                    .split(['\r', '\n'])
                    .map(|s| s.trim_matches(|c| c <= ' '))
                    .filter(|s| !s.is_empty() && !s.starts_with('#'))
                {
                    if key == "LANE" {
                        let lane = parse_native_integer(line)
                            .ok_or_else(|| mate_number_error(key, "Integer", line, false))?;
                        parsed.push_value(tool, field, &lane.to_string())?;
                    } else {
                        parsed.push_value(tool, field, line)?;
                    }
                }
                continue;
            }
            let raw = if tool == BCL_SAM && key == "RUN_START_DATE" {
                let date = parse_run_start(&raw)
                    .ok_or_else(|| mate_number_error(key, "Date", &raw, legacy))?;
                parsed.run_start_date = Some(date);
                // Metrics headers render the converted value using Date.toString().
                native_date_text(date)
            } else if tool == "CollectIlluminaLaneMetrics" && key == "READ_STRUCTURE" {
                ReadStructure::parse(Some(&raw)).and_then(|s|s.to_string_java()).map_err(|_| {
                    if legacy {format!("Problem constructing ReadStructure from the string '{raw}'.")}
                    else {format!("Argument READ_STRUCTURE has a bad value: {raw}. Failure constructing 'ReadStructure' from the string '{raw}'.")}
                })?
            } else if (standalone_metrics(tool)
                || matches!(tool, "CollectDuplicateMetrics" | "CollectMultipleMetrics")
                || matches!(tool, EXTRACT_COMMAND | BCL_FASTQ | BCL_SAM)
                || tool == "BuildBamIndex"
                || (tool == MARK_DUPLICATES && matches!(key.as_str(), "OUTPUT" | "METRICS_FILE")))
                && field.java_type == "java.io.File"
            {
                native_file_name(&raw)
            } else if (standalone_metrics(tool) || tool == "CollectDuplicateMetrics")
                && key == "STOP_AFTER"
            {
                parse_native_long(&raw)
                    .ok_or_else(|| mate_number_error(key, "Long", &raw, legacy))?
                    .to_string()
            } else if tool == "CollectInsertSizeMetrics" && key == "MINIMUM_PCT" {
                CollectInsertSizeMetrics::parse_minimum(&raw)
                    .ok_or_else(|| mate_number_error(key, "Float", &raw, legacy))?
                    .to_string()
            } else if tool == "CollectInsertSizeMetrics" && key == "DEVIATIONS" {
                parse_native_double(&raw)
                    .map_err(|_| mate_number_error(key, "Double", &raw, legacy))?;
                raw
            } else if field.java_type == "java.lang.Integer"
                && (sam_sort_fix_or_merge(tool)
                    || tool == "ReorderSam"
                    || (matches!(tool, MARK_DUPLICATES | "CleanSam" | "BuildBamIndex")
                        && host == Host::Picard)
                    || vcf_order_command(tool)
                    || (tool == "CollectInsertSizeMetrics"
                        && matches!(key.as_str(), "HISTOGRAM_WIDTH" | "MIN_HISTOGRAM_WIDTH"))
                    || (tool == "CollectMultipleMetrics" && key == "STOP_AFTER")
                    || (!raw.is_ascii()
                        && (standalone_metrics(tool)
                            || matches!(
                                tool,
                                HISEQ_COMMAND
                                    | BCL_SAM
                                    | "CollectMultipleMetrics"
                                    | "ValidateSamFile"
                                    | "AddOrReplaceReadGroups"
                                    | "CompareSAMs"
                                    | "FilterVcf"
                                    | "FixVcfHeader"
                                    | "SamFormatConverter"
                                    | MARK_DUPLICATES
                            ))))
            {
                // Integer.parseInt accepts decimal digits from multiple scripts.
                parse_native_integer(&raw)
                    .ok_or_else(|| mate_number_error(key, "Integer", &raw, legacy))?
                    .to_string()
            } else if field.java_type == "java.lang.Integer" {
                raw.parse::<i32>()
                    .map_err(|e|match (tool,legacy){
                        (SIMPLE_MATE | MATE_CIGAR | UMI_MATE | ELC | TILE_SAMPLE | TO_FASTQ | TO_TAGS | "CollectIlluminaBasecallingMetrics" | "ExtractFingerprint" | "IdentifyContaminant", _) => mate_number_error(key, "Integer", &raw, legacy),
                        ("CompareSAMs" | "CheckIlluminaDirectory" | ADAPTER_COMMAND | EXTRACT_COMMAND | BCL_FASTQ | BCL_SAM | HISEQ_COMMAND | SAM_ERROR,true)=>format!("Problem constructing Integer from the string '{raw}'."),
                        ("CompareSAMs" | "CheckIlluminaDirectory" | ADAPTER_COMMAND | EXTRACT_COMMAND | BCL_FASTQ | BCL_SAM | HISEQ_COMMAND | SAM_ERROR,false)=>format!("Argument {key} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'."),
                        (_, false) if host == Host::Gatk => mate_number_error(key, "Integer", &raw, false),
                        _=>format!("Invalid integer for {key}: {e}")
                    })?
                    .to_string()
            } else if field.flag {
                raw.eq_ignore_ascii_case("true").to_string()
            } else {
                raw
            };
            if !legacy && expands_list(field, &raw) {
                let file = fs::read_to_string(&raw).map_err(|e| {
                    if key == "SAM_FILES" {
                        format!("I/O error loading list file:{raw}")
                    } else {
                        format!("Cannot read list {raw}: {e}")
                    }
                })?;
                for line in file
                    .lines()
                    .map(str::trim)
                    .filter(|s| !s.is_empty() && !s.starts_with('#'))
                {
                    parsed.push_value(tool, field, line)?;
                }
            } else {
                parsed.push_value(tool, field, &raw)?;
            }
            parsed.supplied.entry(key.clone()).or_default().push(raw);
        }
        if let Some(error) = positional_error {
            return Err(error.into());
        }
        parsed.supplied.extend(unexpanded);
        if tool == SAM_ERROR && parsed.supplied.contains_key("ERROR_METRICS") {
            parsed
                .supplied
                .insert("ERROR_METRICS".into(), parsed.all("ERROR_METRICS").to_vec());
        }
        if matches!(tool, "CollectRnaSeqMetrics" | "CollectMultipleMetrics")
            && parsed.supplied.contains_key("IGNORE_SEQUENCE")
        {
            let key = "IGNORE_SEQUENCE".to_owned();
            let order = CollectRnaSeqMetrics::orderedIgnoredSequences(parsed.all(&key))?;
            parsed.values.insert(key.clone(), order.clone());
            parsed.supplied.insert(key, order);
        }
        if tool == "CollectRrbsMetrics" && parsed.supplied.contains_key("SEQUENCE_NAMES") {
            let key = "SEQUENCE_NAMES".to_owned();
            let order = CollectRrbsMetrics::orderedSequenceNames(parsed.all(&key))?;
            parsed.values.insert(key.clone(), order.clone());
            parsed.supplied.insert(key, order);
        }
        if tool == "CollectMultipleMetrics" && parsed.supplied.contains_key("PROGRAM") {
            let mut seen = HashSet::new();
            let list = parsed.values.entry("PROGRAM".to_owned()).or_default();
            list.retain(|x| seen.insert(x.clone()));
            parsed.supplied.insert("PROGRAM".into(), list.clone());
        }
        if tool == "CollectAlignmentSummaryMetrics" {
            for key in ["EXPECTED_PAIR_ORIENTATIONS", "ADAPTER_SEQUENCE"] {
                if parsed.supplied.contains_key(key) {
                    let levels = parsed.values.entry(key.to_owned()).or_default();
                    if key == "EXPECTED_PAIR_ORIENTATIONS" {
                        levels.sort_by_key(|x| match x.as_str() {
                            "FR" => 0,
                            "RF" => 1,
                            _ => 2,
                        });
                        levels.dedup();
                    }
                    parsed.supplied.insert(key.to_owned(), levels.clone());
                }
            }
        }
        if matches!(
            tool,
            "CollectInsertSizeMetrics"
                | "CollectMultipleMetrics"
                | "CollectAlignmentSummaryMetrics"
                | "CollectGcBiasMetrics"
                | "CollectRrbsMetrics"
                | "CollectRnaSeqMetrics"
                | "CollectHsMetrics"
                | "CollectTargetedPcrMetrics"
        ) && parsed.supplied.contains_key("METRIC_ACCUMULATION_LEVEL")
        {
            let key = "METRIC_ACCUMULATION_LEVEL".to_owned();
            let mut seen = HashSet::new();
            let levels = parsed.values.entry(key.clone()).or_default();
            levels.retain(|item| seen.insert(item.clone()));
            parsed.supplied.insert(key, levels.clone());
        }
        if (wgs_command(tool) || panel_command(tool))
            && parsed.supplied.contains_key("ALLELE_FRACTION")
        {
            parsed.supplied.insert(
                "ALLELE_FRACTION".into(),
                parsed.all("ALLELE_FRACTION").to_vec(),
            );
        }
        if tool == "FindMendelianViolations" {
            for (key, _) in FindMendelianViolations::CHROMOSOMES {
                let ordered = FindMendelianViolations::ordered_values(parsed.all(key));
                if let Some(values) = parsed.supplied.get_mut(key) {
                    values.clone_from(&ordered);
                }
                parsed.values.insert(key.to_owned(), ordered);
            }
        }
        if tool == "CollectIlluminaBasecallingMetrics"
            && !parsed.flag("help", false)
            && !parsed.flag("version", false)
        {
            for key in ["BASECALLS_DIR", "LANE", "READ_STRUCTURE"] {
                if !parsed.supplied.contains_key(key) {
                    if legacy {
                        return Err(format!("Option '{key}' is required.").into());
                    }
                    return Err(format!(
                        "Argument {key} was missing: Argument '{key}' is required"
                    )
                    .into());
                }
            }
        }
        if tool == TILE_SAMPLE && !parsed.flag("help", false) && !parsed.flag("version", false) {
            for key in ["INPUT", "OUTPUT", "FRACTION"] {
                if parsed.opt(key).is_none() {
                    if parsed.supplied.contains_key(key) {
                        return Err(match key {
                         "FRACTION"=>r#"java.lang.NullPointerException: Cannot invoke "java.lang.Double.doubleValue()" because "this.FRACTION" is null"#,
                         _=>"java.lang.IllegalArgumentException: Cannot check readability of null file.",
                        }.into());
                    }
                    return Err(if legacy {
                        format!("Option '{key}' is required.")
                    } else {
                        format!("Argument {key} was missing: Argument '{key}' is required")
                    }
                    .into());
                }
            }
        }
        if to_fastq(tool) && !parsed.flag("help", false) && !parsed.flag("version", false) {
            let present = |k: &str| parsed.supplied.contains_key(k);
            if tool == TO_TAGS && parsed.all("SEQUENCE_TAG_GROUP").is_empty() {
                return Err(if legacy{"Option 'SEQUENCE_TAG_GROUP' must be specified at least 1 times."}else{"Argument SEQUENCE_TAG_GROUP was missing: Argument 'SEQUENCE_TAG_GROUP' must be specified at least once."}.into());
            }
            if !present("INPUT") {
                return Err(if legacy {
                    "Option 'INPUT' is required."
                } else {
                    "Argument INPUT was missing: Argument 'INPUT' is required"
                }
                .into());
            }
            for name in ["FASTQ", "SECOND_END_FASTQ", "UNPAIRED_FASTQ"] {
                let mut conflicts = Vec::new();
                if name == "FASTQ" && present("OUTPUT_DIR") {
                    conflicts.push("OUTPUT_DIR");
                }
                for key in ["COMPRESS_OUTPUTS_PER_RG", "OUTPUT_PER_RG"] {
                    if present(key) {
                        conflicts.push(key);
                    }
                }
                if present(name) && !conflicts.is_empty() {
                    let keys = conflicts.join(" ");
                    return Err(if legacy{format!("Option '{name}' cannot be used in conjunction with option(s) {keys}")}else{format!("Argument '{name}' cannot be used in conjunction with argument(s) {keys}")}.into());
                }
                if name == "FASTQ" && !present(name) && conflicts.is_empty() {
                    return Err(if legacy{"Option 'FASTQ' is required unless any of [OUTPUT_DIR, COMPRESS_OUTPUTS_PER_RG, OUTPUT_PER_RG] are specified."}else{"Argument FASTQ was missing: Argument 'FASTQ' is required unless any of [OUTPUT_PER_RG, COMPRESS_OUTPUTS_PER_RG, OUTPUT_DIR] are specified."}.into());
                }
            }
        }
        if mate_command(tool) && !parsed.flag("help", false) && !parsed.flag("version", false) {
            let mut required = Vec::with_capacity(4);
            if tool == UMI_MATE {
                required.push("UMI_METRICS_FILE");
            }
            if !legacy {
                required.push("INPUT");
            }
            required.push("OUTPUT");
            if tool != ELC {
                required.push("METRICS_FILE");
            }
            for key in required {
                if parsed.opt(key).is_none() {
                    if parsed.supplied.contains_key(key) {
                        if tool == MARK_DUPLICATES
                            && host == Host::Picard
                            && !legacy
                            && matches!(key, "OUTPUT" | "METRICS_FILE")
                        {
                            continue;
                        }
                        if tool == ELC && key == "OUTPUT" {
                            // Modern parsing accepts null. MetricsFile.write fails later.
                            continue;
                        }
                        return Err("java.lang.IllegalArgumentException: Cannot check readability of null file.".into());
                    }
                    if legacy {
                        return Err(format!("Option '{key}' is required.").into());
                    }
                    return Err(format!(
                        "Argument {key} was missing: Argument '{key}' is required"
                    )
                    .into());
                }
            }
            if parsed.supplied.contains_key("ASSUME_SORTED")
                && parsed.supplied.contains_key("ASSUME_SORT_ORDER")
            {
                return Err(if legacy {
                    "Option 'ASSUME_SORTED' cannot be used in conjunction with option(s) ASSUME_SORT_ORDER"
                } else {
                    "Argument 'ASSUME_SORTED' cannot be used in conjunction with argument(s) ASSUME_SORT_ORDER"
                }.into());
            }
        }
        if tool == "CompareSAMs" && !parsed.flag("help", false) && !parsed.flag("version", false) {
            match parsed.all("SAM_FILES").len() {
                2 => {},
                0 | 1 if legacy => return Err("At least 2 positional arguments must be specified.".into()),
                0 | 1 => return Err("Argument Positional Argument was missing: At least 2 positional arguments must be specified.".into()),
                _ if legacy => return Err("No more than 2 positional arguments may be specified on the command line.".into()),
                _ => return Err("No more than 2 positional arguments may be specified.".into()),
            }
        }
        if host == Host::Gatk && !parsed.flag("help", false) && !parsed.flag("version", false) {
            if !legacy {
                parsed.validate_required(tool, &fields)?;
            }
            if tool == ELC
                && !parsed.supplied.contains_key("MAX_RECORDS_IN_RAM")
                && let Some(limit) = gatk_max_records()
            {
                parsed
                    .values
                    .insert("MAX_RECORDS_IN_RAM".into(), vec![limit.to_string()]);
            }
            // Keep defaults out of supplied: Barclay prints them after explicit arguments.
            if !parsed.supplied.contains_key("COMPRESSION_LEVEL") {
                parsed
                    .values
                    .insert("COMPRESSION_LEVEL".into(), vec![GATK_COMPRESSION.into()]);
            }
        }
        Ok(parsed)
    }

    fn validate_required(&self, tool: &str, fields: &[&ArgDef]) -> NativeResult<()> {
        // The embedded argument schema supplies declaration order, but only
        // the companion help metadata distinguishes required from optional.
        // Conditional alternatives remain with the tool's own validator.
        static REQUIRED: std::sync::OnceLock<HashSet<(&str, &str)>> = std::sync::OnceLock::new();
        let required = REQUIRED.get_or_init(|| {
            let mut entries = HashSet::new();
            for row in crate::NATIVE_HELP.lines() {
                let mut cols = row.splitn(6, '\t');
                let (Some("option"), Some(key), Some("Required"), _, Some(names), Some(body)) = (
                    cols.next(),
                    cols.next(),
                    cols.next(),
                    cols.next(),
                    cols.next(),
                    cols.next(),
                ) else {
                    continue;
                };
                if !body.contains("conjunction") {
                    entries.extend(names.split(',').map(|name| (name, key)));
                }
            }
            entries
        });
        for field in fields {
            let key = field.long.as_str();
            if !required.contains(&(tool, key)) {
                continue;
            }
            if field.collection && self.all(key).is_empty() {
                return Err(format!(
                    "Argument {key} was missing: Argument '{key}' must be specified at least once."
                )
                .into());
            }
            if !field.collection && !self.supplied.contains_key(key) {
                return Err(
                    format!("Argument {key} was missing: Argument '{key}' is required").into(),
                );
            }
        }
        Ok(())
    }

    fn push_value(&mut self, tool: &str, field: &ArgDef, raw: &str) -> NativeResult<()> {
        if tool == "BaitDesigner"
            && field.long == "DESIGN_STRATEGY"
            && let Err(error) = DesignStrategy::parse(raw)
        {
            return Err(if self.legacy { error } else { format!("Argument DESIGN_STRATEGY has a bad value: {raw}. {error} Allowed values are Possible values: {{CenteredConstrained, FixedOffset, Simple}} ") }.into());
        }
        if field.long == "SORT_ORDER" && matches!(tool, "SortSam" | "FixMateInformation") {
            use rupicard_core::picard::sam::merge_bam_alignment::SortOrder as HeaderOrder;

            let sort = tool == "SortSam";
            let invalid = if sort {
                SortOrder::new(raw).is_err()
            } else {
                HeaderOrder::valueOf(raw).is_err()
            };
            if invalid {
                let reason = format!("'{raw}' is not a valid value for SortOrder.");
                if self.legacy {
                    return Err(format!("ERROR: {reason}").into());
                }
                let choices = if sort {
                    ["queryname", "coordinate", "duplicate"]
                        .into_iter()
                        .map(|name| Ok(format!("{name} ({})", SortOrder::new(name)?.getHelpDoc())))
                        .collect::<NativeResult<Vec<_>>>()?
                        .join("\n")
                } else {
                    let names = HeaderOrder::values()
                        .iter()
                        .map(|order| order.name())
                        .collect::<Vec<_>>()
                        .join(", ");
                    format!("Possible values: {{{names}}}")
                };
                return Err(format!(
                    "Argument SORT_ORDER has a bad value: {raw}. {reason} Allowed values are {choices}"
                )
                .into());
            }
        }
        if tool == "ValidateSamFile" {
            use rupicard_core::picard::sam::validate_sam_file::ValidateSamFile;
            ValidateSamFile::check_enum(&field.long, raw, self.legacy)?;
        }
        if standalone_metrics(tool) {
            let invalid = match field.long.as_str() {
                "EXPECTED_PAIR_ORIENTATIONS" if !matches!(raw, "FR" | "RF" | "TANDEM") => {
                    Some(("PairOrientation", "FR, RF, TANDEM"))
                }
                "VALIDATION_STRINGENCY" if !matches!(raw, "STRICT" | "LENIENT" | "SILENT") => {
                    Some(("ValidationStringency", "STRICT, LENIENT, SILENT"))
                }
                _ => None,
            };
            if let Some((kind, choices)) = invalid {
                let problem = format!("'{raw}' is not a valid value for {kind}.");
                if self.legacy {
                    return Err(format!("ERROR: {problem}").into());
                }
                return Err(format!("Argument {} has a bad value: {raw}. {problem} Allowed values are Possible values: {{{choices}}}", field.long).into());
            }
        }
        if (tool == "CollectMultipleMetrics" || standalone_metrics(tool))
            && matches!(field.long.as_str(), "PROGRAM" | "METRIC_ACCUMULATION_LEVEL")
        {
            use rupicard_core::picard::analysis::collect_multiple_metrics::Program;
            let is_program = field.long == "PROGRAM";
            let valid = if is_program {
                Program::VALUES.iter().any(|p| p.name() == raw)
            } else {
                MetricAccumulationLevel::valueOf(raw).is_ok()
            };
            if !valid {
                let name = if is_program {
                    "Program"
                } else {
                    "MetricAccumulationLevel"
                };
                let message = format!("'{raw}' is not a valid value for {name}.");
                if self.legacy {
                    return Err(format!("ERROR: {message}").into());
                }
                let options = if is_program {
                    Program::VALUES
                        .into_iter()
                        .map(|p| format!("{p} ({})", p.getHelpDoc()))
                        .collect::<Vec<_>>()
                        .join("\n")
                } else {
                    "Possible values: {ALL_READS, SAMPLE, LIBRARY, READ_GROUP}".to_owned()
                };
                return Err(format!(
                    "Argument {} has a bad value: {raw}. {message} Allowed values are {options}",
                    field.long
                )
                .into());
            }
        }
        if tool == "CheckIlluminaDirectory"
            && field.long == "DATA_TYPES"
            && !IlluminaDataType::VALUES.iter().any(|v| v.name() == raw)
        {
            let error = format!("'{raw}' is not a valid value for IlluminaDataType.");
            return Err(if self.legacy{error}else{format!("Argument DATA_TYPES has a bad value: {raw}. {error} Allowed values are Possible values: {{Position, BaseCalls, QualityScores, PF, Barcodes}} ")}.into());
        }
        if tool == BCL_FASTQ
            && field.long == "READ_NAME_FORMAT"
            && !matches!(raw, "ILLUMINA" | "CASAVA_1_8")
        {
            let error = format!("'{raw}' is not a valid value for ReadNameFormat.");
            return Err(if self.legacy{error}else{format!("Argument READ_NAME_FORMAT has a bad value: {raw}. {error} Allowed values are Possible values: {{CASAVA_1_8, ILLUMINA}} ")}.into());
        }
        if tool == BCL_SAM
            && field.long == "BARCODE_POPULATION_STRATEGY"
            && !BARCODE_STRATEGIES.iter().any(|(name, _)| *name == raw)
        {
            let error = format!("'{raw}' is not a valid value for PopulateBarcode.");
            let choices = BARCODE_STRATEGIES
                .map(|(name, v)| format!("{name} ({})", v.getHelpDoc()))
                .join("\n");
            return Err(if self.legacy{error}else{format!("Argument BARCODE_POPULATION_STRATEGY has a bad value: {raw}. {error} Allowed values are {choices}")}.into());
        }
        if ((tool == ADAPTER_COMMAND && field.long == "ADAPTERS")
            || (matches!(tool, BCL_FASTQ | BCL_SAM) && field.long == "ADAPTERS_TO_CHECK"))
            && !IlluminaAdapterPair::values()
                .iter()
                .any(|v| v.name() == raw)
        {
            let error = format!("'{raw}' is not a valid value for IlluminaAdapterPair.");
            let choices = IlluminaAdapterPair::values().map(|x| x.name()).join(", ");
            return Err(if self.legacy{error}else{format!("Argument {} has a bad value: {raw}. {error} Allowed values are Possible values: {{{choices}}} ",field.long)}.into());
        }
        // Apply File semantics to each element after list expansion. The
        // String inputs of MergeSamFiles retain IOUtil.getPaths URI handling.
        let value = if (sam_sort_fix_or_merge(tool)
            && matches!(field.long.as_str(), "INPUT" | "OUTPUT" | "INTERVALS")
            || vcf_order_command(tool)
                && matches!(
                    field.long.as_str(),
                    "INPUT" | "OUTPUT" | "SEQUENCE_DICTIONARY"
                ))
            && field.java_type == "java.io.File"
        {
            native_file_name(raw)
        } else if raw.is_empty() && tool != "BuildBamIndex" && field.java_type.ends_with("HtsPath")
        {
            String::from(".")
        } else if tool == "CollectAlignmentSummaryMetrics"
            && field.long == "REFERENCE_SEQUENCE"
            && raw.starts_with("file:")
        {
            // This command uses a File, so a file: prefix is literal.
            std::env::current_dir()?
                .join(native_file_name(raw))
                .to_str()
                .ok_or("Non-UTF8 file name")?
                .to_owned()
        } else if matches!(
            tool,
            MARK_DUPLICATES | "CollectDuplicateMetrics" | "CollectMultipleMetrics"
        ) && field.long == "REFERENCE_SEQUENCE"
            && raw.starts_with("file:")
        {
            let path =
                local_path(raw).map_err(|e| format!("java.lang.IllegalArgumentException: {e}"))?;
            native_file_name(path.to_str().ok_or("Non-UTF8 file name")?)
        } else if matches!(tool, "CompareSAMs" | "ValidateSamFile")
            && field.long == "REFERENCE_SEQUENCE"
            && (raw.starts_with("file:") || !raw.contains("://"))
        {
            let path = local_path(raw)?;
            native_file_name(path.to_str().ok_or("Non-UTF8 file name")?)
        } else if tool == "ValidateSamFile" && matches!(field.long.as_str(), "INPUT" | "OUTPUT") {
            // Retain the URI spelling until validation_path resolves it.
            raw.to_owned()
        } else if tool != "CompareMetrics"
            && !((matches!(
                tool,
                "CompareSAMs"
                    | "CheckDuplicateMarking"
                    | "CollectDuplicateMetrics"
                    | "CollectMultipleMetrics"
                    | TILE_SAMPLE
                    | TO_FASTQ
                    | TO_TAGS
                    | "CheckIlluminaDirectory"
                    | ADAPTER_COMMAND
                    | EXTRACT_COMMAND
                    | "BaitDesigner"
                    | BCL_FASTQ
                    | BCL_SAM
                    | HISEQ_COMMAND
                    | SAM_ERROR
            ) || mate_command(tool)
                || standalone_metrics(tool))
                && field.java_type == "java.io.File")
            && raw.starts_with("file:")
            && crate::argschema::is_path_type(&field.java_type)
        {
            local_path(raw)?
                .to_str()
                .ok_or("Non-UTF8 file name")?
                .to_owned()
        } else {
            raw.to_owned()
        };
        self.values
            .entry(field.long.clone())
            .or_default()
            .push(value);
        Ok(())
    }
    fn mate_option<'a>(&'a self, tool: &'a str, key: &str) -> Option<&'a str> {
        if self.supplied.contains_key(key) {
            self.opt(key)
        } else {
            mate_default(tool, key)
        }
    }
    fn all(&self, key: &str) -> &[String] {
        self.values.get(key).map_or(&[], Vec::as_slice)
    }
    // Barclay prints explicitly supplied values first in declaration order.
    // The legacy parser groups collections and separates defaults by four spaces.
    fn interval_command_line(&self, schema: &ArgSchema, legacy: bool) -> NativeResult<String> {
        self.command_line(schema, "IntervalListTools", legacy)
    }
    fn program_version(&self, name: &str, command: &str) -> String {
        match self.host {
            Host::Gatk => self.host.version(),
            Host::Picard => NativeCommandLine {
                name,
                command,
                legacy: self.legacy,
            }
            .getVersion(),
        }
        .to_owned()
    }

    fn command_line(&self, schema: &ArgSchema, tool: &str, legacy: bool) -> NativeResult<String> {
        let mut supplied = vec![String::from(tool)];
        supplied.extend(
            self.options_files
                .iter()
                .map(|f| format!("OPTIONS_FILE={f}")),
        );
        let mut defaults = Vec::new();
        for d in schema.tool(tool) {
            let key = d.long.as_str();
            let label = if legacy { legacy_name(key) } else { key };
            if tool == BCL_SAM
                && !legacy
                && let Some(values) = self.supplied.get(key)
                && values.iter().any(|v| expands_list(d, v))
            {
                supplied.extend(values.iter().map(|v| format!("--{key} {v}")));
                continue;
            }
            if (tool == ADAPTER_COMMAND && key == "ADAPTERS")
                || (tool == BCL_SAM && key == "ADAPTERS_TO_CHECK")
            {
                let values = self.all(key);
                let dest = if self.supplied.contains_key(key) {
                    &mut supplied
                } else {
                    &mut defaults
                };
                if legacy {
                    dest.push(format!("{key}=[{}]", values.join(", ")))
                } else if values.is_empty() {
                    dest.push(String::new())
                } else {
                    dest.extend(values.iter().map(|v| format!("--{key} {v}")))
                }
                continue;
            }
            if let Some(values) = self.supplied.get(key) {
                let mut rendered = Vec::with_capacity(values.len());
                for value in values {
                    rendered.push(match d.java_type.as_str() {
                        "java.lang.Boolean" => value.to_ascii_lowercase(),
                        // The java.io.File argument in the PED report is a
                        // directory. UnixFileSystem collapses duplicate slashes
                        // and removes the final slash, except at the root.
                        "java.io.File"
                            if mate_command(tool)
                                || matches!(
                                    tool,
                                    "FindMendelianViolations"
                                        | "CompareMetrics"
                                        | "CompareSAMs"
                                        | TILE_SAMPLE
                                        | HISEQ_COMMAND
                                        | EXTRACT_COMMAND
                                        | BCL_FASTQ
                                        | BCL_SAM
                                        | SAM_ERROR
                                        | ADAPTER_COMMAND
                                        | "CollectIlluminaBasecallingMetrics"
                                        | "CollectIlluminaLaneMetrics"
                                        | "CheckFingerprint"
                                        | "CalculateFingerprintMetrics"
                                        | "CrosscheckFingerprints"
                                        | "CrosscheckReadGroupFingerprints"
                                ) =>
                        {
                            let mut path = String::with_capacity(value.len());
                            for ch in value.chars() {
                                if ch != '/' || !path.ends_with('/') {
                                    path.push(ch);
                                }
                            }
                            if path.len() > 1 && path.ends_with('/') {
                                path.pop();
                            }
                            path
                        }
                        "java.lang.Integer" if value == "null" => value.clone(),
                        "java.lang.Integer" => value.parse::<i32>()?.to_string(),
                        "java.lang.Float" if tool == "CollectInsertSizeMetrics" => {
                            CollectInsertSizeMetrics::minimum_text(value.parse::<f32>()?)
                        }
                        "java.lang.Double" => native_double_text(parse_native_double(value)?),
                        "java.lang.Long" if tool == TILE_SAMPLE && value == "null" => value.clone(),
                        "java.lang.Long" => value.parse::<i64>()?.to_string(),
                        _ => value.clone(),
                    });
                }
                if tool == "CollectOxoGMetrics" && key == "CONTEXTS" {
                    use rupicard_core::picard::analysis::collect_oxo_g_metrics::CollectOxoGMetrics;
                    rendered = CollectOxoGMetrics::ordered_contexts(&rendered);
                }
                if tool == "CollectSequencingArtifactMetrics" && key == "CONTEXTS_TO_PRINT" {
                    use rupicard_core::picard::analysis::artifacts::collect_sequencing_artifact_metrics::CollectSequencingArtifactMetrics;
                    rendered = CollectSequencingArtifactMetrics::ordered_contexts(&rendered);
                }
                if key == "SAM_FILES" {
                    supplied.extend(rendered);
                } else if legacy {
                    let text = if d.collection {
                        format!("[{}]", rendered.join(", "))
                    } else {
                        rendered.remove(0)
                    };
                    supplied.push(format!("{label}={text}"));
                } else {
                    if rendered.is_empty() {
                        supplied.push(String::new());
                    }
                    for v in rendered {
                        supplied.push(format!("--{key} {v}"));
                    }
                }
            } else {
                if tool == "FindMendelianViolations"
                    && FindMendelianViolations::CHROMOSOMES
                        .iter()
                        .any(|(name, _)| *name == key)
                {
                    let values = self.all(key);
                    if legacy {
                        defaults.push(format!("{label}=[{}]", values.join(", ")));
                    } else {
                        defaults.extend(values.iter().map(|v| format!("--{key} {v}")));
                    }
                    continue;
                }
                if tool == SAM_ERROR && key == "ERROR_METRICS" {
                    if legacy {
                        defaults.push(format!("{label}=[{}]", self.all(key).join(", ")))
                    } else {
                        defaults.extend(self.all(key).iter().map(|v| format!("--{key} {v}")))
                    }
                    continue;
                }
                let constructor_limit;
                if (tool == "CollectMultipleMetrics"
                    && matches!(key, "PROGRAM" | "METRIC_ACCUMULATION_LEVEL"))
                    || ((wgs_command(tool) || panel_command(tool)) && key == "ALLELE_FRACTION")
                    || (matches!(
                        tool,
                        "CollectInsertSizeMetrics"
                            | "CollectGcBiasMetrics"
                            | "CollectRrbsMetrics"
                            | "CollectRnaSeqMetrics"
                            | "CollectHsMetrics"
                            | "CollectTargetedPcrMetrics"
                    ) && key == "METRIC_ACCUMULATION_LEVEL")
                    || (tool == "CollectAlignmentSummaryMetrics"
                        && matches!(
                            key,
                            "EXPECTED_PAIR_ORIENTATIONS"
                                | "ADAPTER_SEQUENCE"
                                | "METRIC_ACCUMULATION_LEVEL"
                        ))
                {
                    let values = self.all(key);
                    if legacy {
                        defaults.push(format!("{label}=[{}]", values.join(", ")));
                    } else {
                        defaults.extend(values.iter().map(|x| format!("--{key} {x}")));
                    }
                    continue;
                }
                let value = match key {
                    key if tool == "BaitDesigner"
                        && BaitDesigner::DEFAULTS.iter().any(|(name, _)| *name == key) =>
                    {
                        BaitDesigner::DEFAULTS
                            .iter()
                            .find(|(name, _)| *name == key)
                            .unwrap()
                            .1
                    }
                    "ASSUME_SORTED" | "COLLECT_ALIGNMENT_INFORMATION"
                        if tool == "CollectAlignmentSummaryMetrics" =>
                    {
                        "true"
                    }
                    "MAX_INSERT_SIZE" if tool == "CollectAlignmentSummaryMetrics" => "100000",
                    "CLIP_OVERLAPPING_READS" if tool == "CollectHsMetrics" => "true",
                    "NEAR_DISTANCE" if panel_command(tool) => "250",
                    "MINIMUM_MAPPING_QUALITY" | "MINIMUM_BASE_QUALITY"
                        if tool == "CollectHsMetrics" =>
                    {
                        "20"
                    }
                    "MINIMUM_MAPPING_QUALITY" if tool == "CollectTargetedPcrMetrics" => "1",
                    "MINIMUM_BASE_QUALITY" if tool == "CollectTargetedPcrMetrics" => "0",
                    "COVERAGE_CAP" if panel_command(tool) => "200",
                    "SAMPLE_SIZE" if panel_command(tool) => "10000",
                    "ASSUME_SORTED" if tool == "CollectMultipleMetrics" => "true",
                    "ASSUME_SORTED" if tool == "CollectRnaSeqMetrics" => "true",
                    "MINIMUM_LENGTH" if tool == "CollectRnaSeqMetrics" => "500",
                    "RRNA_FRAGMENT_PERCENTAGE" if tool == "CollectRnaSeqMetrics" => "0.8",
                    "END_BIAS_BASES" if tool == "CollectRnaSeqMetrics" => "100",
                    "ASSUME_SORTED" if tool == "CollectGcBiasMetrics" => "true",
                    "SCAN_WINDOW_SIZE" if tool == "CollectGcBiasMetrics" => "100",
                    "MINIMUM_GENOME_FRACTION" if tool == "CollectGcBiasMetrics" => "1.0E-5",
                    "MINIMUM_READ_LENGTH" if tool == "CollectRrbsMetrics" => "5",
                    "C_QUALITY_THRESHOLD" if tool == "CollectRrbsMetrics" => "20",
                    "NEXT_BASE_QUALITY_THRESHOLD" if tool == "CollectRrbsMetrics" => "10",
                    "MAX_MISMATCH_RATE" if tool == "CollectRrbsMetrics" => "0.1",
                    "MINIMUM_PCT" if tool == "CollectInsertSizeMetrics" => "0.05",
                    "DEVIATIONS" if tool == "CollectInsertSizeMetrics" => "10.0",
                    "ASSUME_SORTED" if tool == "CollectInsertSizeMetrics" => "true",
                    "MINIMUM_MAPPING_QUALITY" if tool == "CollectRawWgsMetrics" => "0",
                    "MINIMUM_BASE_QUALITY" if tool == "CollectRawWgsMetrics" => "3",
                    "COVERAGE_CAP" if tool == "CollectRawWgsMetrics" => "100000",
                    "LOCUS_ACCUMULATION_CAP" if tool == "CollectRawWgsMetrics" => "200000",
                    "MINIMUM_MAPPING_QUALITY" | "MINIMUM_BASE_QUALITY" if wgs_command(tool) => "20",
                    "COVERAGE_CAP" if wgs_command(tool) => "250",
                    "LOCUS_ACCUMULATION_CAP" if wgs_command(tool) => "100000",
                    "STOP_AFTER" if wgs_command(tool) => "-1",
                    "SAMPLE_SIZE" if wgs_command(tool) => "10000",
                    "READ_LENGTH" if wgs_command(tool) => "150",
                    _ if mate_command(tool)
                        && let Some(value) = mate_default(tool, key) =>
                    {
                        value
                    }
                    "CROSSCHECK_MODE" => "CHECK_SAME_SAMPLE",
                    "CROSSCHECK_BY" => "READGROUP",
                    "LOD_THRESHOLD"
                        if matches!(
                            tool,
                            "CrosscheckFingerprints" | "CrosscheckReadGroupFingerprints"
                        ) =>
                    {
                        "0.0"
                    }
                    "GENOTYPING_ERROR_RATE" => "0.01",
                    "LOSS_OF_HET_RATE" => "0.5",
                    "MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK" => "3.0",
                    "CALCULATE_TUMOR_AWARE_RESULTS" => "true",
                    "TEST_INPUT_READABILITY"
                        if matches!(
                            tool,
                            "CrosscheckFingerprints" | "CrosscheckReadGroupFingerprints"
                        ) =>
                    {
                        "true"
                    }
                    "NUM_THREADS"
                    | "EXIT_CODE_WHEN_MISMATCH"
                    | "EXIT_CODE_WHEN_NO_VALID_CHECKS"
                        if matches!(
                            tool,
                            "CrosscheckFingerprints" | "CrosscheckReadGroupFingerprints"
                        ) =>
                    {
                        "1"
                    }
                    "GENOTYPE_LOD_THRESHOLD" if tool == "CalculateFingerprintMetrics" => "3.0",
                    "NUMBER_OF_SAMPLING" if tool == "CalculateFingerprintMetrics" => "100",
                    "CALCULATE_BY" if tool == "CalculateFingerprintMetrics" => "READGROUP",
                    "TEST_INPUT_READABILITY" if tool == "CalculateFingerprintMetrics" => "true",
                    "GENOTYPE_LOD_THRESHOLD" if tool == "CheckFingerprint" => "5.0",
                    "EXIT_CODE_WHEN_EXPECTED_SAMPLE_NOT_FOUND" if tool == "CheckFingerprint" => "1",
                    "EXIT_CODE_WHEN_NO_VALID_CHECKS" if tool == "CheckFingerprint" => "2",
                    "MIN_BASE_Q" | "MIN_MAPPING_Q" if tool == SAM_ERROR => "20",
                    "PRIOR_Q" if tool == SAM_ERROR => "30",
                    "LONG_HOMOPOLYMER" if tool == SAM_ERROR => "6",
                    "LOCATION_BIN_SIZE" if tool == SAM_ERROR => "2500",
                    "PROGRESS_STEP_INTERVAL" if tool == SAM_ERROR => "100000",
                    "FILE_EXTENSION" if tool == SAM_ERROR => "",
                    "MAX_LOCI" if tool == SAM_ERROR => "0",
                    "NUM_PROCESSORS" if matches!(tool, BCL_SAM | BCL_FASTQ) => "0",
                    "APPLY_EAMSS_FILTER" | "FORCE_GC" | "SORT" | "INCLUDE_NON_PF_READS"
                        if matches!(tool, BCL_SAM | BCL_FASTQ) =>
                    {
                        "true"
                    }
                    "MAX_READS_IN_RAM_PER_TILE" if matches!(tool, BCL_SAM | BCL_FASTQ) => "-1",
                    "READ_NAME_FORMAT" if tool == BCL_FASTQ => "CASAVA_1_8",
                    "MIN_TRIMMED_LENGTH" if tool == BCL_FASTQ => "20",
                    "PLATFORM" if tool == BCL_SAM => "ILLUMINA",
                    "MOLECULAR_INDEX_TAG" if tool == BCL_SAM => "RX",
                    "MOLECULAR_INDEX_BASE_QUALITY_TAG" if tool == BCL_SAM => "QX",
                    "BARCODE_POPULATION_STRATEGY" if tool == BCL_SAM => "ORPHANS_ONLY",
                    "NUM_PROCESSORS" | "MAX_MISMATCHES" | "MIN_MISMATCH_DELTA"
                        if matches!(tool, EXTRACT_COMMAND | BCL_SAM | BCL_FASTQ) =>
                    {
                        "1"
                    }
                    "MINIMUM_BASE_QUALITY"
                        if matches!(tool, EXTRACT_COMMAND | BCL_SAM | BCL_FASTQ) =>
                    {
                        "0"
                    }
                    "MINIMUM_QUALITY" | "MAX_NO_CALLS"
                        if matches!(tool, EXTRACT_COMMAND | BCL_SAM | BCL_FASTQ) =>
                    {
                        "2"
                    }
                    "DISTANCE_MODE" if matches!(tool, EXTRACT_COMMAND | BCL_SAM | BCL_FASTQ) => {
                        "HAMMING"
                    }
                    "PROB_EXPLICIT_READS" if tool == HISEQ_COMMAND => "0.0",
                    "N_CYCLES" if tool == HISEQ_COMMAND => "24",
                    "NUM_PROCESSORS" if tool == HISEQ_COMMAND => "1",
                    "PAIRED_RUN" if tool == ADAPTER_COMMAND => continue,
                    "MIN_MATCH_BASES_SE" if tool == ADAPTER_COMMAND => "12",
                    "MIN_MATCH_BASES_PE" if tool == ADAPTER_COMMAND => "6",
                    "MAX_ERROR_RATE_SE" | "MAX_ERROR_RATE_PE" if tool == ADAPTER_COMMAND => "0.1",
                    "ADAPTER_TRUNCATION_LENGTH" if tool == ADAPTER_COMMAND => "30",
                    "PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN"
                        if tool == ADAPTER_COMMAND =>
                    {
                        "100"
                    }
                    "NUM_ADAPTERS_TO_KEEP" if tool == ADAPTER_COMMAND => "1",
                    _ if tool == "CollectIndependentReplicateMetrics"
                        && matches!(
                            key,
                            "MINIMUM_GQ"
                                | "MINIMUM_MQ"
                                | "MINIMUM_BQ"
                                | "STOP_AFTER"
                                | "BARCODE_TAG"
                                | "BARCODE_BQ"
                                | "MINIMUM_BARCODE_BQ"
                                | "FILTER_UNPAIRED_READS"
                                | "PROGRESS_STEP_INTERVAL"
                        ) =>
                    {
                        match key {
                            "MINIMUM_GQ" => "90",
                            "MINIMUM_MQ" => "40",
                            "MINIMUM_BQ" => "17",
                            "STOP_AFTER" => "0",
                            "BARCODE_TAG" => "RX",
                            "BARCODE_BQ" => "QX",
                            "MINIMUM_BARCODE_BQ" => "30",
                            "FILTER_UNPAIRED_READS" => "true",
                            _ => "100000",
                        }
                    }
                    "MINIMUM_QUALITY_SCORE" if tool == "CollectOxoGMetrics" => "20",
                    "MINIMUM_MAPPING_QUALITY" if tool == "CollectOxoGMetrics" => "30",
                    "MINIMUM_INSERT_SIZE" if tool == "CollectOxoGMetrics" => "60",
                    "MAXIMUM_INSERT_SIZE" if tool == "CollectOxoGMetrics" => "600",
                    "USE_OQ" | "INCLUDE_NON_PF_READS" if tool == "CollectOxoGMetrics" => "true",
                    "CONTEXT_SIZE" if tool == "CollectOxoGMetrics" => "1",
                    "STOP_AFTER" if tool == "CollectOxoGMetrics" => "2147483647",
                    "MINIMUM_QUALITY_SCORE" if tool == "CollectSequencingArtifactMetrics" => "20",
                    "MINIMUM_MAPPING_QUALITY" if tool == "CollectSequencingArtifactMetrics" => "30",
                    "MINIMUM_INSERT_SIZE" if tool == "CollectSequencingArtifactMetrics" => "60",
                    "MAXIMUM_INSERT_SIZE" if tool == "CollectSequencingArtifactMetrics" => "600",
                    "USE_OQ" | "ASSUME_SORTED" if tool == "CollectSequencingArtifactMetrics" => {
                        "true"
                    }
                    "CONTEXT_SIZE" if tool == "CollectSequencingArtifactMetrics" => "1",
                    "LOW_MQ_THRESHOLD" if tool == "CompareSAMs" => "3",
                    "THREAD_COUNT" if tool == "FindMendelianViolations" => "1",
                    "MIN_GQ" if tool == "FindMendelianViolations" => "30",
                    "MIN_DP" if tool == "FindMendelianViolations" => "0",
                    "MIN_HET_FRACTION" if tool == "FindMendelianViolations" => "0.3",
                    "THREAD_COUNT" if tool == "CollectVariantCallingMetrics" => "1",
                    "NUM_PROCESSORS" if tool == "CollectArraysVariantCallingMetrics" => "0",
                    "CALL_RATE_PF_THRESHOLD" if tool == "CollectArraysVariantCallingMetrics" => {
                        "0.98"
                    }
                    "INTERSECT_INTERVALS" if tool == "GenotypeConcordance" => "true",
                    "MIN_GQ" | "MIN_DP" if tool == "GenotypeConcordance" => "0",
                    "STOP_AFTER" if tool == TILE_SAMPLE => continue,
                    "REMOVE_DUPLICATE_INFORMATION" if tool == TILE_SAMPLE => "true",
                    "READ_NAME_REGEX" if tool == TILE_SAMPLE => {
                        ReadNameParser::DEFAULT_READ_NAME_REGEX
                    }
                    "STOP_AFTER" | "PADDING" | "BREAK_BANDS_AT_MULTIPLES_OF" => "0",
                    "USE_ORIGINAL_QUALITIES" | "ASSUME_SORTED"
                        if matches!(
                            tool,
                            "CollectQualityYieldMetrics"
                                | "CollectQualityYieldMetricsSNVQ"
                                | "CollectQualityYieldMetricsFlow"
                                | "CollectBaseDistributionByCycle"
                                | "QualityScoreDistribution"
                                | "MeanQualityByCycle"
                                | "CollectDuplicateMetrics"
                        ) =>
                    {
                        "true"
                    }
                    "flow-fill-empty-bins-value" => "0.0",
                    "RANDOM_SEED" => "1",
                    "MINIMUM_MQ" | "MINIMUM_BARCODE_BQ"
                        if tool == "CollectUmiPrevalenceMetrics" =>
                    {
                        "30"
                    }
                    "BARCODE_TAG" if tool == "CollectUmiPrevalenceMetrics" => "RX",
                    "BARCODE_BQ" if tool == "CollectUmiPrevalenceMetrics" => "BQ",
                    "FILTER_UNPAIRED_READS" if tool == "CollectUmiPrevalenceMetrics" => "true",
                    "PROGRESS_STEP_INTERVAL" if tool == "CollectUmiPrevalenceMetrics" => "1000000",
                    "LOD_THRESHOLD" if tool == "ClusterCrosscheckMetrics" => "0.0",
                    "MINIMUM_MAPPING_QUALITY" if tool == "CollectJumpingLibraryMetrics" => "0",
                    "TAIL_LIMIT" if tool == "CollectJumpingLibraryMetrics" => "10000",
                    "CHIMERA_KB_MIN" if tool == "CollectJumpingLibraryMetrics" => "100000",
                    "PROBABILITY" => "1.0",
                    "STRATEGY" => "ConstantMemory",
                    "ACCURACY" => "1.0E-4",
                    "SCATTER_COUNT" => "1",
                    "SORT" => "true",
                    "ACTION" => "CONCAT",
                    "SUBDIVISION_MODE" => "INTERVAL_SUBDIVISION",
                    "OUTPUT_VALUE" => "NONE",
                    "VERBOSITY" => "INFO",
                    "VALIDATION_STRINGENCY" => "STRICT",
                    "COMPRESSION_LEVEL" => self.opt(key).unwrap_or("5"),
                    "MAX_RECORDS_IN_RAM" if tool == ELC => {
                        if let Some(value) = self.opt(key) {
                            value
                        } else {
                            constructor_limit = EstimateLibraryComplexity::new()
                                .max_records_in_ram
                                .to_string();
                            &constructor_limit
                        }
                    }
                    "MAX_RECORDS_IN_RAM" => "500000",
                    "help" | "version" | "showHidden" if legacy => continue,
                    _ if d.flag => "false",
                    _ => continue,
                };
                defaults.push(if legacy {
                    format!("{label}={value}")
                } else {
                    format!("--{key} {value}")
                });
            }
        }
        // The legacy parser appends three spaces after explicit arguments.
        // The first default, when present, contributes the fourth space.
        if legacy && matches!(tool, ELC | MATE_CIGAR) && defaults.is_empty() {
            return Ok(format!("{}   ", supplied.join(" ")));
        }
        Ok([supplied.join(" "), defaults.join(" ")].join(if legacy { "    " } else { " " }))
    }
    fn opt(&self, key: &str) -> Option<&str> {
        self.values.get(key)?.first().map(String::as_str)
    }
    fn req(&self, key: &str) -> NativeResult<&str> {
        self.opt(key)
            .ok_or_else(|| format!("Missing required {key}").into())
    }
    fn flag(&self, key: &str, default: bool) -> bool {
        self.opt(key)
            .map_or(default, |s| s.eq_ignore_ascii_case("true"))
    }
    fn int(&self, key: &str, default: i32) -> NativeResult<i32> {
        Ok(self
            .opt(key)
            .map(str::parse)
            .transpose()?
            .unwrap_or(default))
    }
    fn split_options(&self) -> NativeResult<SplitOptions<'_>> {
        if self.opt("SPLIT_TO_N_READS").is_some() && self.opt("SPLIT_TO_N_FILES").is_some() {
            return Err("SPLIT_TO_N_READS and SPLIT_TO_N_FILES cannot be used together".into());
        }
        Ok(SplitOptions {
            files: self.int("SPLIT_TO_N_FILES", 0)?,
            reads: self.int("SPLIT_TO_N_READS", 0)?,
            total: self
                .opt("TOTAL_READS_IN_INPUT")
                .map(str::parse)
                .transpose()?
                .unwrap_or(0),
            prefix: self.opt("OUT_PREFIX").unwrap_or("shard"),
        })
    }
}

fn merge_bam_alignment(opts: &Options, policy: &str) -> NativeResult<i32> {
    use rupicard_core::picard::sam::{
        abstract_alignment_merger::UnmappingReadStrategy as Unmap,
        merge_bam_alignment::{
            MergeBamAlignment, PairOrientation, PrimaryAlignmentStrategy, SortOrder,
        },
    };
    let conflict: Vec<_> = ["READ1_ALIGNED_BAM", "READ2_ALIGNED_BAM"]
        .into_iter()
        .filter(|k| !opts.all(k).is_empty())
        .collect();
    if !opts.all("ALIGNED_BAM").is_empty() && !conflict.is_empty() {
        let (arg, lower) = if opts.legacy {
            ("Option", "option")
        } else {
            ("Argument", "argument")
        };
        return Err(format!(
            "{arg} 'ALIGNED_BAM' cannot be used in conjunction with {lower}(s) {}",
            conflict.join(" ")
        )
        .into());
    }
    let required = |key: &str| -> NativeResult<String> {
        if let Some(value) = opts.opt(key) {
            return Ok(value.to_owned());
        }
        Err(if opts.legacy {
            format!("Option '{key}' is required.")
        } else {
            format!("Argument {key} was missing: Argument '{key}' is required")
        }
        .into())
    };
    let unmapped = required("UNMAPPED_BAM")?;
    let output = required("OUTPUT")?;
    let reference = required("REFERENCE_SEQUENCE")?;
    let string = |key: &str| opts.opt(key).map(str::to_owned);
    let sorted = |key: &str| {
        let mut values = opts.all(key).to_vec();
        values.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
        values.dedup();
        values
    };
    let invalid = |key: &str, name: &str, value: &str| {
        if opts.legacy {
            format!("'{value}' is not a valid value for {name}.")
        } else {
            format!(
                "Argument {key} has a bad value: {value}. '{value}' is not a valid value for {name}."
            )
        }
    };
    let orientations = opts
        .all("EXPECTED_ORIENTATIONS")
        .iter()
        .map(|name| {
            PairOrientation::valueOf(name)
                .map_err(|_| invalid("EXPECTED_ORIENTATIONS", "PairOrientation", name))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let order = opts.opt("SORT_ORDER").unwrap_or("coordinate");
    let sort_order =
        SortOrder::valueOf(order).map_err(|_| invalid("SORT_ORDER", "SortOrder", order))?;
    let method = opts.opt("PRIMARY_ALIGNMENT_STRATEGY").unwrap_or("BestMapq");
    let strategy = PrimaryAlignmentStrategy::new(method).map_err(|_| {
        invalid(
            "PRIMARY_ALIGNMENT_STRATEGY",
            "PrimaryAlignmentStrategy",
            method,
        )
    })?;
    let unmapping = match opts
        .opt("UNMAPPED_READ_STRATEGY")
        .unwrap_or("DO_NOT_CHANGE")
    {
        "DO_NOT_CHANGE" => Unmap::DO_NOT_CHANGE,
        "DO_NOT_CHANGE_INVALID" => Unmap::DO_NOT_CHANGE_INVALID,
        "COPY_TO_TAG" => Unmap::COPY_TO_TAG,
        "MOVE_TO_TAG" => Unmap::MOVE_TO_TAG,
        other => {
            return Err(invalid("UNMAPPED_READ_STRATEGY", "UnmappingReadStrategy", other).into());
        }
    };
    let tmp = opts.all("TMP_DIR");
    for dir in tmp {
        let _ = std::fs::create_dir_all(dir);
    }
    let mut job = MergeBamAlignment {
        io: AlignmentIo {
            reference: Some(reference.into()),
            policy: policy.to_owned(),
            index: opts.flag("CREATE_INDEX", false),
            md5: opts.flag("CREATE_MD5_FILE", false),
            compression: opts.int("COMPRESSION_LEVEL", 5)?,
            max_records: Some(opts.int("MAX_RECORDS_IN_RAM", 500000)?),
            tmp: tmp.last().map(Into::into),
        },
        unmapped,
        output,
        aligned: opts.all("ALIGNED_BAM").to_vec(),
        read1: opts.all("READ1_ALIGNED_BAM").to_vec(),
        read2: opts.all("READ2_ALIGNED_BAM").to_vec(),
        program_id: string("PROGRAM_RECORD_ID"),
        program_version: string("PROGRAM_GROUP_VERSION"),
        program_command: string("PROGRAM_GROUP_COMMAND_LINE"),
        program_name: string("PROGRAM_GROUP_NAME"),
        paired_run: Some(opts.flag("PAIRED_RUN", true)),
        jump_size: opts.opt("JUMP_SIZE").map(str::parse).transpose()?,
        add_pg: opts.flag("ADD_PG_TAG_TO_READS", true),
        clip_adapters: opts.flag("CLIP_ADAPTERS", true),
        bisulfite: opts.flag("IS_BISULFITE_SEQUENCE", false),
        aligned_only: opts.flag("ALIGNED_READS_ONLY", false),
        max_gaps: opts.int("MAX_INSERTIONS_OR_DELETIONS", 1)?,
        retain: opts.all("ATTRIBUTES_TO_RETAIN").to_vec(),
        remove: opts.all("ATTRIBUTES_TO_REMOVE").to_vec(),
        reverse: sorted("ATTRIBUTES_TO_REVERSE"),
        revcomp: sorted("ATTRIBUTES_TO_REVERSE_COMPLEMENT"),
        read1_trim: opts.int("READ1_TRIM", 0)?,
        read2_trim: opts.int("READ2_TRIM", 0)?,
        orientations,
        keep_proper: opts.flag("ALIGNER_PROPER_PAIR_FLAGS", false),
        sort_order,
        strategy,
        clip_overlap: opts.flag("CLIP_OVERLAPPING_READS", true),
        hard_clip: opts.flag("HARD_CLIP_OVERLAPPING_READS", false),
        include_secondary: opts.flag("INCLUDE_SECONDARY_ALIGNMENTS", true),
        mate_cigar: opts.flag("ADD_MATE_CIGAR", true),
        unmap_contaminant: opts.flag("UNMAP_CONTAMINANT_READS", false),
        min_unclipped: opts.int("MIN_UNCLIPPED_BASES", 32)?,
        matching_tags: opts.all("MATCHING_DICTIONARY_TAGS").to_vec(),
        unmapping,
    };
    if let Some(errors) = job.customCommandLineValidation() {
        return Err(errors.join("\n").into());
    }
    if opts.supplied.contains_key("ADD_MATE_CIGAR") && opts.opt("ADD_MATE_CIGAR").is_none() {
        return Err(r#"java.lang.NullPointerException: Cannot invoke "java.lang.Boolean.booleanValue()" because "this.ADD_MATE_CIGAR" is null"#.into());
    }
    job.doWork()
}

fn run_check(path: &str) -> NativeResult<i32> {
    preflight::check_input(
        Path::new(path),
        std::env::current_dir().ok().as_deref(),
        false,
    )
    .map_err(|e| format!("Cannot read input {path:?}: {e}"))?;
    let (status, code) = CheckTerminatorBlock::doWork(path).map_err(|err| match err {
        CheckError::Unreadable { message, .. } => message,
        CheckError::Read(e) => format!("Exception reading terminator block of file: {path}: {e}"),
    })?;
    eprintln!("{status}");
    Ok(code)
}
/// SplitSamByLibrary uses new File(".").getAbsoluteFile() as the output default.
/// Barclay wraps the expanded text at 90 UTF-16 code units before indenting it.
fn split_library_output_help(template: &str) -> NativeResult<String> {
    let directory = std::env::current_dir()?.join(".");
    let bytes = directory.as_os_str().as_encoded_bytes();
    // The pinned JVM decodes user.dir as ASCII in the C and POSIX locales.
    let mut path = directory.to_string_lossy();
    if !bytes.is_ascii()
        && ["LC_ALL", "LC_CTYPE", "LANG"]
            .into_iter()
            .filter_map(std::env::var_os)
            .find(|v| !v.is_empty())
            .is_none_or(|v| v == "C" || v == "POSIX")
    {
        path = bytes
            .iter()
            .map(|&b| {
                if b.is_ascii() {
                    char::from(b)
                } else {
                    '\u{fffd}'
                }
            })
            .collect::<String>()
            .into();
    }
    Ok(wrap_description(&template.replace("{cwd}", &path)))
}

fn wrap_description(expanded: &str) -> String {
    let mut lines = Vec::new();
    let paragraphs = expanded.replace("\r\n", "\n").replace('\r', "\n");
    for paragraph in paragraphs.split('\n') {
        let mut rest = paragraph.trim_start_matches(' ');
        while rest.encode_utf16().count() > 90 {
            let Some(cut) = rest
                .match_indices(' ')
                .map(|(index, _)| index)
                .take_while(|&index| rest[..index].encode_utf16().count() <= 90)
                .last()
                .or_else(|| rest.find(' '))
            else {
                break;
            };
            lines.push(&rest[..cut]);
            rest = rest[cut + 1..].trim_start_matches(' ');
        }
        lines.push(rest);
    }
    while lines.last() == Some(&"") {
        lines.pop();
    }
    lines.join("\n                              ")
}

/// The descriptions are Picard documentation. Names, argument types and aliases come
/// from the same schema used for parsing. Shared options carry one description per variant.
fn command_help(schema: &ArgSchema, tool: &str, show_hidden: bool) -> NativeResult<String> {
    command_help_for(schema, tool, show_hidden, Host::Picard)
}

fn command_help_for(
    schema: &ArgSchema,
    tool: &str,
    show_hidden: bool,
    host: Host,
) -> NativeResult<String> {
    use std::fmt::Write as _;
    let docs = crate::NATIVE_HELP;
    let decode = |text: &str| {
        // Only a trailing escape represents a final space. Preserve paths such as \stdin.
        let mut decoded = text.replace("\\n", "\n").replace("\\t", "\t");
        if decoded.ends_with("\\s") {
            decoded.truncate(decoded.len() - 2);
            decoded.push(' ');
        }
        decoded
    };
    let mut summary = None;
    let mut options = std::collections::HashMap::new();
    for line in docs.lines().filter(|l| !l.starts_with('#')) {
        let parts: Vec<_> = line.split('\t').collect();
        match parts.as_slice() {
            ["tool", name, experimental, body] if *name == tool => {
                summary = Some((*experimental == "1", *body))
            }
            ["option", key, section, hidden, commands, body]
                if commands.split(',').any(|t| t == tool) =>
            {
                let previous = options.insert(*key, (*section, *hidden == "1", *body));
                if previous.is_some() {
                    return Err(format!("Duplicate help for {tool} {key}").into());
                }
            }
            _ => {}
        }
    }
    let (experimental, summary) = summary.ok_or_else(|| format!("Missing help for {tool}"))?;
    let mut out = String::new();
    if experimental {
        out.push_str("\n\n**EXPERIMENTAL FEATURE - USE AT YOUR OWN RISK**\n\n");
    }
    writeln!(
        out,
        "USAGE: {tool} [arguments]\n\n{}\n{}\n",
        decode(summary),
        host.version()
    )?;
    let mut fields: Vec<_> = schema.tool(tool).into_iter().collect();
    fields.sort_by_cached_key(|d| d.long.to_ascii_lowercase());
    let mut printed_section = false;
    for group in ["Positional", "Required", "Optional", "Advanced"] {
        let mut heading = false;
        for d in &fields {
            let name = d.long.as_str();
            let &(section, hidden, body) = options
                .get(name)
                .ok_or_else(|| format!("Missing help for {tool} {name}"))?;
            if group != section || (hidden && !show_hidden) {
                continue;
            }
            if !heading {
                if matches!(group, "Required" | "Positional") || printed_section {
                    out.push('\n');
                }
                writeln!(out, "{group} Arguments:\n")?;
                heading = true;
                printed_section = true;
            }
            let mut label = if group == "Positional" {
                String::from("--POSITIONAL (must be first)")
            } else {
                format!("--{name}")
            };
            for alias in &d.aliases {
                write!(label, ",-{alias}")?;
            }
            let kind = d
                .java_type
                .rsplit(['.', '$'])
                .next()
                .unwrap_or(&d.java_type);
            write!(label, " <{kind}>")?;
            if label.len() > 30 {
                writeln!(out, "{label}")?;
                label.clear();
            }
            let mut description = decode(body);
            if host == Host::Gatk && name == "COMPRESSION_LEVEL" {
                description = description.replace(
                    "Default value: 5.",
                    &format!("Default value: {GATK_COMPRESSION}."),
                );
            }
            if host == Host::Gatk
                && tool == ELC
                && name == "MAX_RECORDS_IN_RAM"
                && let Some(limit) = gatk_max_records()
                && let Some((text, _)) = description.rsplit_once("Default value: ")
            {
                let text = text.replace("\n                              ", " ");
                description = wrap_description(&format!("{text}Default value: {limit}. "));
            }
            if tool == "SplitSamByLibrary" && name == "OUTPUT" {
                description = split_library_output_help(&description)?;
            }
            writeln!(out, "{label:<30}{description}\n")?;
        }
    }
    Ok(out)
}

fn bait_designer_options(opts: &Options) -> NativeResult<BaitDesignerOptions> {
    let defaults = BaitDesignerOptions::default();
    let primer = |key: &str, default: Option<String>| {
        if opts.supplied.contains_key(key) {
            opts.opt(key).map(str::to_owned)
        } else {
            default
        }
    };
    Ok(BaitDesignerOptions {
        targets: opts.req("TARGETS")?.to_owned(),
        reference: opts.req("REFERENCE_SEQUENCE")?.to_owned(),
        design_name: opts.opt("DESIGN_NAME").map(str::to_owned),
        output_directory: opts.opt("OUTPUT_DIRECTORY").map(str::to_owned),
        left_primer: primer("LEFT_PRIMER", defaults.left_primer),
        right_primer: primer("RIGHT_PRIMER", defaults.right_primer),
        strategy: DesignStrategy::parse(opts.opt("DESIGN_STRATEGY").unwrap_or("FixedOffset"))?,
        bait_size: opts.int("BAIT_SIZE", 120)?,
        minimum_baits: opts.int("MINIMUM_BAITS_PER_TARGET", 2)?,
        bait_offset: opts.int("BAIT_OFFSET", 80)?,
        padding: opts.int("PADDING", 0)?,
        repeat_tolerance: opts.int("REPEAT_TOLERANCE", 50)?,
        pool_size: opts.int("POOL_SIZE", 55000)?,
        fill_pools: opts.flag("FILL_POOLS", true),
        design_on_target_strand: opts.flag("DESIGN_ON_TARGET_STRAND", false),
        merge_nearby_targets: opts.flag("MERGE_NEARBY_TARGETS", true),
        output_agilent_files: opts.flag("OUTPUT_AGILENT_FILES", true),
    })
}

fn configure_barcodes(opts: &Options, base: &mut ExtractBarcodesProgram) -> NativeResult<()> {
    base.BASECALLS_DIR = opts.opt("BASECALLS_DIR").map(str::to_owned);
    base.METRICS_FILE = opts.opt("METRICS_FILE").map(str::to_owned);
    base.INPUT_PARAMS_FILE = opts.opt("INPUT_PARAMS_FILE").map(str::to_owned);
    base.READ_STRUCTURE = opts.opt("READ_STRUCTURE").map(str::to_owned);
    base.LANE = Some(
        opts.all("LANE")
            .iter()
            .map(|v| v.parse::<i32>())
            .collect::<Result<Vec<_>, _>>()?,
    );
    base.COMPRESS_OUTPUTS = opts.flag("COMPRESS_OUTPUTS", false);
    base.MAX_MISMATCHES = opts.int("MAX_MISMATCHES", 1)?;
    base.MIN_MISMATCH_DELTA = opts.int("MIN_MISMATCH_DELTA", 1)?;
    base.MAX_NO_CALLS = opts.int("MAX_NO_CALLS", 2)?;
    base.MINIMUM_BASE_QUALITY = opts.int("MINIMUM_BASE_QUALITY", 0)?;
    base.MINIMUM_QUALITY = opts.int("MINIMUM_QUALITY", 2)?;
    if opts.supplied.contains_key("DISTANCE_MODE") {
        base.DISTANCE_MODE = DistanceMetric::VALUES
            .into_iter()
            .find(|m| Some(m.name()) == opts.opt("DISTANCE_MODE"));
    }
    Ok(())
}
fn check_export_args(opts: &Options, sam: bool) -> NativeResult<()> {
    let provided = |k: &str| opts.supplied.contains_key(k);
    let require = |k: &str, alternatives: &[&str], required: bool| -> NativeResult<()> {
        let mut hits = alternatives
            .iter()
            .copied()
            .filter(|p| provided(p))
            .collect::<Vec<_>>();
        if provided(k) && !hits.is_empty() {
            if sam && opts.legacy {
                hits.reverse();
            }
            let others = hits.join(" ");
            return Err(if opts.legacy {
                format!("Option '{k}' cannot be used in conjunction with option(s) {others}")
            } else {
                format!("Argument '{k}' cannot be used in conjunction with argument(s) {others}")
            }
            .into());
        }
        let explicit_null = !opts.legacy
            && provided(k)
            && if sam {
                matches!(
                    k,
                    "RUN_BARCODE" | "SEQUENCING_CENTER" | "OUTPUT" | "SAMPLE_ALIAS"
                )
            } else {
                matches!(
                    k,
                    "RUN_BARCODE" | "OUTPUT_PREFIX" | "BASECALLS_DIR" | "READ_STRUCTURE"
                )
            };
        if required && !explicit_null && opts.all(k).is_empty() && hits.is_empty() {
            let mut msg = if opts.legacy {
                format!("Option '{k}' is required")
            } else {
                format!("Argument {k} was missing: Argument '{k}' is required")
            };
            if !alternatives.is_empty() {
                if opts.legacy {
                    let names = alternatives
                        .iter()
                        .rev()
                        .copied()
                        .collect::<Vec<_>>()
                        .join(", ");
                    msg.push_str(&format!(" unless any of [{names}] are specified"));
                } else {
                    let names = alternatives.join(", ");
                    msg.push_str(&format!(" unless one of {{[{names}]}} are provided"));
                }
            }
            if opts.legacy {
                msg.push('.')
            }
            return Err(msg.into());
        }
        Ok(())
    };
    if sam {
        let libs = ["BARCODE_PARAMS", "LIBRARY_PARAMS"];
        require("OUTPUT", &libs, true)?;
        require("RUN_BARCODE", &[], true)?;
        require("SAMPLE_ALIAS", &libs, true)?;
        require("LIBRARY_NAME", &libs, false)?;
        require("SEQUENCING_CENTER", &[], true)?;
        require("BARCODE_PARAMS", &["LIBRARY_PARAMS"], false)?;
        require("FIRST_TILE", &["PROCESS_SINGLE_TILE"], false)?;
    } else {
        require("OUTPUT_PREFIX", &["MULTIPLEX_PARAMS"], true)?;
        require("RUN_BARCODE", &[], true)?;
    }
    if !opts.legacy {
        require("LANE", &[], true)?;
    }
    require("READ_STRUCTURE", &[], true)?;
    require("BASECALLS_DIR", &[], true)
}

fn export_adapters(opts: &Options) -> NativeResult<Vec<IlluminaAdapterId>> {
    opts.all("ADAPTERS_TO_CHECK")
        .iter()
        .map(|name| {
            IlluminaAdapterPair::values()
                .into_iter()
                .find(|a| a.name() == name)
                .ok_or_else(|| {
                    format!("'{name}' is not a valid value for IlluminaAdapterPair.").into()
                })
        })
        .collect()
}

fn parse_basecalls_fastq(
    opts: &Options,
    launch: &ParsedLaunch,
) -> NativeResult<IlluminaBasecallsToFastq> {
    check_export_args(opts, false)?;
    let mut c = IlluminaBasecallsToFastq::default();
    c.set_null_arguments(|k| opts.supplied.contains_key(k) && opts.opt(k).is_none());
    configure_barcodes(opts, &mut c.args)?;
    c.BARCODES_DIR = opts.opt("BARCODES_DIR").map(Into::into);
    c.OUTPUT_PREFIX = opts.opt("OUTPUT_PREFIX").map(Into::into);
    c.RUN_BARCODE = opts.opt("RUN_BARCODE").map(str::to_owned);
    c.MACHINE_NAME = opts.opt("MACHINE_NAME").map(str::to_owned);
    c.FLOWCELL_BARCODE = opts.opt("FLOWCELL_BARCODE").map(str::to_owned);
    c.MULTIPLEX_PARAMS = opts.opt("MULTIPLEX_PARAMS").map(str::to_owned);
    c.ADAPTERS_TO_CHECK = Some(
        export_adapters(opts)?
            .into_iter()
            .map(|a| Some(AdapterRef::Illumina(a)))
            .collect(),
    );
    c.FIVE_PRIME_ADAPTER = opts.opt("FIVE_PRIME_ADAPTER").map(str::to_owned);
    c.THREE_PRIME_ADAPTER = opts.opt("THREE_PRIME_ADAPTER").map(str::to_owned);
    c.NUM_PROCESSORS = opts.int("NUM_PROCESSORS", c.NUM_PROCESSORS)?;
    c.FIRST_TILE = opts.opt("FIRST_TILE").map(str::parse).transpose()?;
    c.TILE_LIMIT = opts.opt("TILE_LIMIT").map(str::parse).transpose()?;
    c.APPLY_EAMSS_FILTER = opts.flag("APPLY_EAMSS_FILTER", c.APPLY_EAMSS_FILTER);
    c.FORCE_GC = opts.flag("FORCE_GC", c.FORCE_GC);
    c.SORT = opts.flag("SORT", c.SORT);
    c.MAX_READS_IN_RAM_PER_TILE =
        opts.int("MAX_READS_IN_RAM_PER_TILE", c.MAX_READS_IN_RAM_PER_TILE)?;
    c.INCLUDE_NON_PF_READS = opts.flag("INCLUDE_NON_PF_READS", c.INCLUDE_NON_PF_READS);
    c.IGNORE_UNEXPECTED_BARCODES =
        opts.flag("IGNORE_UNEXPECTED_BARCODES", c.IGNORE_UNEXPECTED_BARCODES);
    c.READ_NAME_FORMAT = match opts.opt("READ_NAME_FORMAT") {
        Some("ILLUMINA") => ReadNameFormat::ILLUMINA,
        Some("CASAVA_1_8") | None => ReadNameFormat::CASAVA_1_8,
        Some(v) => return Err(format!("'{v}' is not a valid value for ReadNameFormat.").into()),
    };
    c.MATCH_BARCODES_INLINE = opts.flag("MATCH_BARCODES_INLINE", c.MATCH_BARCODES_INLINE);
    c.TRIMMING_QUALITY = opts.opt("TRIMMING_QUALITY").map(str::parse).transpose()?;
    c.MIN_TRIMMED_LENGTH = opts.int("MIN_TRIMMED_LENGTH", c.MIN_TRIMMED_LENGTH)?;
    c.CREATE_MD5_FILE = launch.md5;
    c.COMPRESSION_LEVEL = launch.compression;
    if let Some(n) = launch.max_records {
        c.MAX_RECORDS_IN_RAM = n;
    }
    Ok(c)
}

const BARCODE_STRATEGIES: [(&str, PopulateBarcode); 3] = [
    ("ORPHANS_ONLY", PopulateBarcode::ORPHANS_ONLY),
    ("INEXACT_MATCH", PopulateBarcode::INEXACT_MATCH),
    ("ALWAYS", PopulateBarcode::ALWAYS),
];

fn parse_basecalls_sam(
    opts: &Options,
    launch: &ParsedLaunch,
) -> NativeResult<IlluminaBasecallsToSam> {
    check_export_args(opts, true)?;
    let mut c = IlluminaBasecallsToSam::default();
    let is_null = |k: &str| opts.supplied.contains_key(k) && opts.opt(k).is_none();
    c.set_null_arguments(
        is_null("NUM_PROCESSORS"),
        is_null("SORT"),
        is_null("MATCH_BARCODES_INLINE"),
    );
    configure_barcodes(opts, &mut c.base)?;
    c.BARCODES_DIR = opts.opt("BARCODES_DIR").map(Into::into);
    c.OUTPUT = opts.opt("OUTPUT").map(Into::into);
    c.RUN_BARCODE = opts.opt("RUN_BARCODE").map(str::to_owned);
    c.SAMPLE_ALIAS = opts.opt("SAMPLE_ALIAS").map(str::to_owned);
    c.READ_GROUP_ID = opts.opt("READ_GROUP_ID").map(str::to_owned);
    c.LIBRARY_NAME = opts.opt("LIBRARY_NAME").map(str::to_owned);
    c.SEQUENCING_CENTER = opts.opt("SEQUENCING_CENTER").map(str::to_owned);
    c.RUN_START_DATE = opts.opt("RUN_START_DATE").and(opts.run_start_date);
    c.INCLUDE_BC_IN_RG_TAG = opts.flag("INCLUDE_BC_IN_RG_TAG", c.INCLUDE_BC_IN_RG_TAG);
    c.BARCODE_PARAMS = opts.opt("BARCODE_PARAMS").map(str::to_owned);
    c.LIBRARY_PARAMS = opts.opt("LIBRARY_PARAMS").map(str::to_owned);
    c.ADAPTERS_TO_CHECK = export_adapters(opts)?;
    c.FIVE_PRIME_ADAPTER = opts.opt("FIVE_PRIME_ADAPTER").map(str::to_owned);
    c.THREE_PRIME_ADAPTER = opts.opt("THREE_PRIME_ADAPTER").map(str::to_owned);
    c.NUM_PROCESSORS = opts.int("NUM_PROCESSORS", c.NUM_PROCESSORS)?;
    c.FIRST_TILE = opts.opt("FIRST_TILE").map(str::parse).transpose()?;
    c.TILE_LIMIT = opts.opt("TILE_LIMIT").map(str::parse).transpose()?;
    c.PROCESS_SINGLE_TILE = opts
        .opt("PROCESS_SINGLE_TILE")
        .map(str::parse)
        .transpose()?;
    c.APPLY_EAMSS_FILTER = opts.flag("APPLY_EAMSS_FILTER", c.APPLY_EAMSS_FILTER);
    c.MAX_READS_IN_RAM_PER_TILE =
        opts.int("MAX_READS_IN_RAM_PER_TILE", c.MAX_READS_IN_RAM_PER_TILE)?;
    c.INCLUDE_NON_PF_READS = opts.flag("INCLUDE_NON_PF_READS", c.INCLUDE_NON_PF_READS);
    c.IGNORE_UNEXPECTED_BARCODES =
        opts.flag("IGNORE_UNEXPECTED_BARCODES", c.IGNORE_UNEXPECTED_BARCODES);
    for (key, field) in [
        ("PLATFORM", &mut c.PLATFORM),
        ("MOLECULAR_INDEX_TAG", &mut c.MOLECULAR_INDEX_TAG),
        (
            "MOLECULAR_INDEX_BASE_QUALITY_TAG",
            &mut c.MOLECULAR_INDEX_BASE_QUALITY_TAG,
        ),
    ] {
        if opts.supplied.contains_key(key) {
            *field = opts.opt(key).map(str::to_owned);
        }
    }
    c.TAG_PER_MOLECULAR_INDEX.borrow_mut().extend(
        opts.all("TAG_PER_MOLECULAR_INDEX")
            .iter()
            .cloned()
            .map(Some),
    );
    if opts.supplied.contains_key("BARCODE_POPULATION_STRATEGY") {
        c.BARCODE_POPULATION_STRATEGY = BARCODE_STRATEGIES
            .into_iter()
            .find(|(v, _)| Some(*v) == opts.opt("BARCODE_POPULATION_STRATEGY"))
            .map(|x| x.1);
    }
    c.INCLUDE_BARCODE_QUALITY = opts.flag("INCLUDE_BARCODE_QUALITY", c.INCLUDE_BARCODE_QUALITY);
    c.SORT = opts.flag("SORT", c.SORT);
    c.MATCH_BARCODES_INLINE = opts.flag("MATCH_BARCODES_INLINE", c.MATCH_BARCODES_INLINE);
    if let Some(n) = launch.max_records {
        c.MAX_RECORDS_IN_RAM = n;
    }
    Ok(c)
}

// RUN_START_DATE uses java.util.Date(String), not the ISO parser used by
// FastqToSam. The field order is determined as each token is consumed.
struct RunDate {
    year: Option<i32>,
    month: i32,
    day: i32,
    clock: [i32; 3],
    minutes_west: i32,
}

impl RunDate {
    fn number(&mut self, n: i32, before: u8, after: u8) -> Option<()> {
        // The JDK narrows the day, zero-based month and clock fields to
        // signed bytes before normalizing the date.
        let narrow = |v: i32| i32::from(v as i8);
        if before == b'+' || (before == b'-' && self.year.is_some()) {
            if !matches!(self.minutes_west, -1 | 0) {
                return None;
            }
            let mins = if n < 24 {
                n.wrapping_mul(60)
            } else {
                n / 100 * 60 + n % 100
            };
            self.minutes_west = if before == b'+' {
                mins.wrapping_neg()
            } else {
                mins
            };
        } else if n >= 70 {
            if self.year.is_some() || (after > b' ' && !matches!(after, b',' | b'/')) {
                return None;
            }
            self.year = Some(n);
        } else if after == b':' {
            *self.clock[..2].iter_mut().find(|v| **v < 0)? = narrow(n);
        } else if after == b'/' {
            if self.month < 0 {
                self.month = narrow(n.wrapping_sub(1));
            } else if self.day < 0 {
                self.day = narrow(n);
            } else {
                return None;
            }
        } else if after > b' ' && !matches!(after, b',' | b'-') {
            return None;
        } else if self.clock[0] >= 0 && self.clock[1] < 0 {
            self.clock[1] = narrow(n);
        } else if self.clock[1] >= 0 && self.clock[2] < 0 {
            self.clock[2] = narrow(n);
        } else if self.day < 0 {
            self.day = narrow(n);
        } else if self.year.is_none() && self.month >= 0 {
            self.year = Some(n);
        } else {
            return None;
        }
        Some(())
    }

    fn word(&mut self, text: &str) -> Option<()> {
        // A prefix of at least two letters selects the last matching
        // dictionary entry, so "Ju" is July and "Ma" is May.
        const MONTHS: [&str; 12] = [
            "january",
            "february",
            "march",
            "april",
            "may",
            "june",
            "july",
            "august",
            "september",
            "october",
            "november",
            "december",
        ];
        const WEEKDAYS: [&str; 7] = [
            "monday",
            "tuesday",
            "wednesday",
            "thursday",
            "friday",
            "saturday",
            "sunday",
        ];
        const ZONES: [(&str, i32); 11] = [
            ("gmt", 0),
            ("ut", 0),
            ("utc", 0),
            ("est", 300),
            ("edt", 240),
            ("cst", 360),
            ("cdt", 300),
            ("mst", 420),
            ("mdt", 360),
            ("pst", 480),
            ("pdt", 420),
        ];
        if text.len() < 2 {
            return None;
        }
        let prefix = |s: &str| {
            s.get(..text.len())
                .is_some_and(|t| t.eq_ignore_ascii_case(text))
        };
        if let Some((_, minutes)) = ZONES.iter().find(|(name, _)| prefix(name)) {
            self.minutes_west = *minutes;
        } else if let Some(index) = MONTHS.iter().rposition(|s| prefix(s)) {
            if self.month >= 0 {
                return None;
            }
            self.month = index as i32;
        } else if prefix("am") || prefix("pm") {
            let hour = &mut self.clock[0];
            if !(1..=12).contains(hour) {
                return None;
            }
            *hour = *hour % 12 + if prefix("pm") { 12 } else { 0 };
        } else if !WEEKDAYS.iter().any(|s| prefix(s)) {
            return None;
        }
        Some(())
    }

    fn millis(self) -> Option<i64> {
        if self.month < 0 || self.day < 0 {
            return None;
        }
        let mut year = self.year?;
        if (0..100).contains(&year) {
            let current = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .ok()?
                .as_secs();
            let mut y = 1970;
            let mut days = current / 86400;
            loop {
                let n = if y % 4 == 0 && (y % 100 != 0 || y % 400 == 0) {
                    366
                } else {
                    365
                };
                if days < n {
                    break;
                }
                days -= n;
                y += 1;
            }
            let start = y - 80;
            year += start / 100 * 100;
            if year < start {
                year += 100;
            }
        }
        let [hour, minute, second] = self.clock.map(|n| n.max(0));
        let month = self.month + 1;
        let day = self.day;
        // Date selects the Gregorian calendar by input year. Use the
        // next equivalent Gregorian year to avoid the ISO helper's
        // October 1582 cutover, then move back one 400-year cycle.
        let cutover = year == 1582;
        if cutover {
            year += 400;
        }
        let iso = format!("{year:04}-{month:02}-{day:02}T{hour:02}:{minute:02}:{second:02}Z");
        let mut millis = FastqToSam::parse_date(&iso).ok()?.getTime();
        if cutover {
            millis -= 146_097 * 86_400_000;
        }
        if self.minutes_west == -1 {
            Some(IlluminaBasecallsToSam::local_run_date(millis))
        } else {
            Some(millis.wrapping_add(i64::from(self.minutes_west.wrapping_mul(60_000))))
        }
    }
}

fn parse_run_start(input: &str) -> Option<i64> {
    let mut date = RunDate {
        year: None,
        month: -1,
        day: -1,
        clock: [-1; 3],
        minutes_west: -1,
    };
    let mut before = 0;
    let mut it = input.bytes().peekable();
    while let Some(ch) = it.next() {
        match ch {
            0..=b' ' | b',' => continue,
            b'(' => {
                let mut depth = 1;
                for b in it.by_ref() {
                    if b == b'(' {
                        depth += 1;
                    }
                    if b == b')' {
                        depth -= 1;
                        if depth == 0 {
                            break;
                        }
                    }
                }
                continue;
            }
            b'/' | b':' | b'-' | b'+' => {
                before = ch;
                continue;
            }
            b'0'..=b'9' => {
                let mut n = i32::from(ch - b'0');
                while let Some(b) = it.next_if(u8::is_ascii_digit) {
                    n = n.wrapping_mul(10).wrapping_add(i32::from(b - b'0'));
                }
                date.number(n, before, it.peek().copied().unwrap_or(0))?;
            }
            b'a'..=b'z' | b'A'..=b'Z' => {
                let start = input.len() - it.len() - 1;
                while it.next_if(u8::is_ascii_alphabetic).is_some() {}
                date.word(&input[start..input.len() - it.len()])?;
            }
            _ => return None,
        }
        before = 0;
    }
    date.millis()
}

// Barclay parses typed arguments and checks required fields before Picard
// sets up temporary directories. Tool-specific validation follows setup.
enum Prepared {
    Fastq(Box<IlluminaBasecallsToFastq>),
    Sam(Box<IlluminaBasecallsToSam>),
}
struct CliProgram<'a> {
    tool: &'a str,
    schema: Option<ArgSchema>,
    options: Option<Options>,
    prepared: Option<Prepared>,
}
impl CliProgram<'_> {
    fn launch(&mut self, host: Host, opts: Options, args: &[String]) -> NativeResult<ParsedLaunch> {
        let tool = self.tool;
        let schema = self.schema.as_ref().ok_or("Command has already run")?;
        // These requests finish in argument parsing, before the program creates any files.
        if opts.flag("help", false) {
            eprint!(
                "{}",
                match host {
                    Host::Picard => command_help(schema, tool, opts.flag("showHidden", false))?,
                    Host::Gatk =>
                        command_help_for(schema, tool, opts.flag("showHidden", false), host)?,
                }
            );
            return Ok(ParsedLaunch {
                run: false,
                ..ParsedLaunch::default()
            });
        }
        if opts.flag("version", false) {
            eprintln!("{}", host.version());
            return Ok(ParsedLaunch {
                run: false,
                ..ParsedLaunch::default()
            });
        }
        // Missing required arguments stop parsing before TMP_DIR is prepared.
        if standalone_metrics(tool) || matches!(tool, "SortSam" | "CleanSam") {
            let required = if tool == "SortSam" {
                &["INPUT", "OUTPUT", "SORT_ORDER"][..]
            } else {
                &["INPUT", "OUTPUT"][..]
            };
            for &key in required {
                if !opts.supplied.contains_key(key) {
                    return Err(if opts.legacy {
                        format!("Option '{key}' is required.")
                    } else {
                        format!("Argument {key} was missing: Argument '{key}' is required")
                    }
                    .into());
                }
            }
        }
        if matches!(tool, "ValidateSamFile" | "BuildBamIndex")
            && !opts.supplied.contains_key("INPUT")
        {
            return Err(if opts.legacy {
                "Option 'INPUT' is required."
            } else {
                "Argument INPUT was missing: Argument 'INPUT' is required"
            }
            .into());
        }
        if tool == HISEQ_COMMAND {
            for key in ["BASECALLS_DIR", "OUTPUT", "LANE"] {
                if opts.opt(key).is_none() {
                    return Err(if opts.legacy {
                        format!("Option '{key}' is required.")
                    } else {
                        format!("Argument {key} was missing: Argument '{key}' is required")
                    }
                    .into());
                }
            }
        }
        // Validate before opening any file. The legacy parser accepts the
        // two enum defaults in ViewSam. The modern parser requires both.
        let required: &[&str] = match tool {
            "BaitDesigner" => &["TARGETS", "DESIGN_NAME", "REFERENCE_SEQUENCE"],
            "ViewSam" if !opts.legacy => &["INPUT", "ALIGNMENT_STATUS", "PF_STATUS"],
            "AccumulateVariantCallingMetrics" | "MakeVcfSampleNameMap" => &["INPUT"],
            // The legacy parser permits an empty VCF list for VcfToAdpc.
            "VcfToAdpc" if !opts.legacy => &["VCF"],
            _ => &[],
        };
        for &key in required {
            if tool == "BaitDesigner" && key == "DESIGN_NAME" && opts.supplied.contains_key(key) {
                continue;
            }
            if opts.all(key).is_empty() {
                if opts.legacy {
                    return Err(
                        format!("Option '{key}' must be specified at least 1 times.").into(),
                    );
                }
                return Err(
                    format!("Argument {key} was missing: Argument '{key}' is required").into(),
                );
            }
        }
        // CommandLineProgram.instanceMain constructs a StringHeader before starting any tool.
        if tool != HISEQ_COMMAND && args.iter().any(|arg| arg.contains('\n')) {
            return Err("Supplied String contains illegal character '\n'.".into());
        }
        if (mate_command(tool) && tool != MARK_DUPLICATES) || tool == TILE_SAMPLE || to_fastq(tool)
        {
            if opts.supplied.contains_key("VERBOSITY") && opts.opt("VERBOSITY").is_none() {
                return Err(r#"java.lang.NullPointerException: Cannot invoke "htsjdk.samtools.util.Log$LogLevel.ordinal()" because "htsjdk.samtools.util.Log.globalLogLevel" is null"#.into());
            }
            if opts.supplied.contains_key("VALIDATION_STRINGENCY")
                && opts.opt("VALIDATION_STRINGENCY").is_none()
            {
                return Err(
                    "java.lang.IllegalArgumentException: null validationStringency not allowed"
                        .into(),
                );
            }
        }
        if !matches!(
            opts.opt("VERBOSITY").unwrap_or("INFO"),
            "DEBUG" | "INFO" | "WARNING" | "ERROR"
        ) {
            return Err("Invalid VERBOSITY".into());
        }

        if self.requiresReference() {
            opts.req("REFERENCE_SEQUENCE")?;
        }
        let max_records = if opts.supplied.contains_key("MAX_RECORDS_IN_RAM")
            && opts.opt("MAX_RECORDS_IN_RAM").is_none()
        {
            None
        } else if opts.opt("MAX_RECORDS_IN_RAM").is_some() {
            Some(opts.int("MAX_RECORDS_IN_RAM", 500000)?)
        } else if tool == ELC {
            Some(EstimateLibraryComplexity::new().max_records_in_ram)
        } else {
            ParsedLaunch::default().max_records
        };
        let compression = opts.int("COMPRESSION_LEVEL", 5)?;
        if matches!(tool, EXTRACT_COMMAND | BCL_FASTQ | BCL_SAM) && !(0..=9).contains(&compression)
        {
            return Err(format!(
                "java.lang.IllegalArgumentException: Invalid compression level: {compression}"
            )
            .into());
        }
        let launch = ParsedLaunch {
            command: opts.command_line(schema, tool, opts.legacy)?,
            run: true,
            reference: opts.opt("REFERENCE_SEQUENCE").map(str::to_owned),
            tmp: opts
                .values
                .get("TMP_DIR")
                .into_iter()
                .flatten()
                .map(std::path::PathBuf::from)
                .collect(),
            level: opts.opt("VERBOSITY").unwrap_or("INFO").to_owned(),
            policy: opts
                .opt("VALIDATION_STRINGENCY")
                .unwrap_or("STRICT")
                .to_owned(),
            compression,
            max_records,
            index: opts.flag("CREATE_INDEX", false),
            md5: opts.flag("CREATE_MD5_FILE", false),
        };
        self.prepared = match tool {
            BCL_FASTQ => Some(Prepared::Fastq(Box::new(parse_basecalls_fastq(
                &opts, &launch,
            )?))),
            BCL_SAM => Some(Prepared::Sam(Box::new(parse_basecalls_sam(
                &opts, &launch,
            )?))),
            _ => None,
        };
        self.options = Some(opts);
        Ok(launch)
    }
}

#[allow(non_snake_case)]
impl NativeProgram for CliProgram<'_> {
    fn use_jdk_inflater(&self) -> bool {
        self.options
            .as_ref()
            .is_some_and(|opts| opts.flag("USE_JDK_INFLATER", false))
    }
    fn requiresReference(&self) -> bool {
        self.tool == "BaitDesigner"
            || self.tool == "ExtractSequences" && ExtractSequences::requiresReference()
    }
    fn parse_options(&mut self, parser: ParserKind, args: &[String]) -> NativeResult<ParsedLaunch> {
        let schema = self.schema.as_ref().ok_or("Command has already run")?;
        let opts = Options::parse_with(schema, self.tool, args, parser == ParserKind::Legacy)?;
        self.launch(Host::Picard, opts, args)
    }
    fn customCommandLineValidation(
        &mut self,
        state: &CommandLineProgram,
    ) -> NativeResult<Option<Vec<String>>> {
        if self.tool == "BaitDesigner" {
            return Ok(bait_designer_options(
                self.options.as_ref().ok_or("Missing parsed arguments")?,
            )?
            .custom_command_line_validation());
        }
        if self.tool == HISEQ_COMMAND {
            let opts = self.options.as_mut().ok_or("Missing parsed arguments")?;
            let mut command = Box::<CollectHiSeqXPfFailMetrics>::default();
            command.BASECALLS_DIR = opts.req("BASECALLS_DIR")?.to_owned();
            command.OUTPUT = opts.req("OUTPUT")?.to_owned();
            command.LANE = Some(opts.req("LANE")?.parse()?);
            command.PROB_EXPLICIT_READS =
                parse_native_double(opts.opt("PROB_EXPLICIT_READS").unwrap_or("0"))?;
            command.NUM_PROCESSORS = opts.int("NUM_PROCESSORS", 1)?;
            command.N_CYCLES = opts.int("N_CYCLES", 24)?;
            if let Some(errors) = command.customCommandLineValidation() {
                return Ok(Some(errors));
            }
            // The Java StringHeader rejects line feeds after custom validation.
            if state.args.command.contains('\n') {
                return Err("java.lang.IllegalArgumentException: Supplied String contains illegal character '\n'.".into());
            }
            opts.hiseq = Some(command);
        }
        Ok(None)
    }
    fn doWork(&mut self, state: &CommandLineProgram) -> NativeResult<i32> {
        if let Some(prepared) = self.prepared.take() {
            return match prepared {
                Prepared::Fastq(mut c) => {
                    use rupicard_core::picard::illumina::illumina_basecalls_to_fastq::command_error;
                    c.TMP_DIR.clone_from(&state.args.tmp);
                    if let Some(messages) =
                        c.customCommandLineValidation().map_err(command_error)?
                    {
                        return Err(messages.join("\n").into());
                    }
                    c.args.headers = state.getMetricsFile();
                    c.doWork().map_err(command_error)
                }
                Prepared::Sam(mut c) => {
                    c.TMP_DIR.clone_from(&state.args.tmp);
                    c.REFERENCE_SEQUENCE.clone_from(&state.reference_file);
                    if let Some(messages) = c.customCommandLineValidation()? {
                        return Err(messages.join("\n").into());
                    }
                    c.base.headers = state.getMetricsFile();
                    c.doWork()
                }
            };
        }
        let options = self.options.take().ok_or("Missing parsed arguments")?;
        let empty_input = alignment_options(self.tool) && options.opt("INPUT") == Some("");
        let empty_output = alignment_options(self.tool) && options.opt("OUTPUT") == Some("");
        let result = run_tool(
            self.tool,
            self.schema.take().ok_or("Missing argument schema")?,
            options,
            state,
        );
        if (empty_input || empty_output)
            && let Err(ref cause) = result
        {
            // Java's empty Path denotes the current directory. Preserve earlier
            // validation errors and translate only the failed local path access.
            let context =
                if empty_input && cause.to_string().contains("Cannot read non-existent file:") {
                    "htsjdk.samtools.SAMException: Cannot read file because it is a directory: "
                } else if empty_output
                    && cause
                        .downcast_ref::<std::io::Error>()
                        .is_some_and(|e| e.kind() == std::io::ErrorKind::NotFound)
                {
                    "htsjdk.samtools.util.RuntimeIOException: Error opening file: "
                } else {
                    return result;
                };
            if let Ok(path) =
                rupicard_core::picard::nio::picard_hts_path::PicardHtsPath::from_local_file(Some(
                    std::path::Path::new(""),
                ))
            {
                let url = path.as_hts().to_string();
                return Err(format!("{context}{}", url.replacen("file:", "file://", 1)).into());
            }
        }
        result
    }
}

struct GatkProgram<'a, E> {
    cli: CliProgram<'a>,
    encoder: Option<E>,
}

#[allow(non_snake_case)]
impl<E> NativeProgram for GatkProgram<'_, E>
where
    E: FnOnce(bool, &mut dyn FnMut() -> Result<i32, String>) -> Result<i32, String>,
{
    fn use_jdk_inflater(&self) -> bool {
        self.cli.use_jdk_inflater()
    }

    fn requiresReference(&self) -> bool {
        self.cli.requiresReference()
    }

    fn parse_options(&mut self, parser: ParserKind, args: &[String]) -> NativeResult<ParsedLaunch> {
        let tool = self.cli.tool;
        let schema = self.cli.schema.as_ref().ok_or("Command has already run")?;
        let legacy = parser == ParserKind::Legacy;
        match Options::parse_for(schema, tool, args, legacy, Host::Gatk) {
            Ok(opts) => self.cli.launch(Host::Gatk, opts, args),
            Err(err) => {
                // Only argument errors become Picard's nonzero return. Runtime
                // failures, including those from doWork, propagate to GATK.
                let message = err.to_string();
                if legacy || message.starts_with("java.") || err.is::<std::io::Error>() {
                    return Err(err);
                }
                eprintln!(
                    "{}\n{message}",
                    command_help_for(schema, tool, false, Host::Gatk)?
                );
                Ok(ParsedLaunch {
                    run: false,
                    ..ParsedLaunch::default()
                })
            }
        }
    }

    fn customCommandLineValidation(
        &mut self,
        state: &CommandLineProgram,
    ) -> NativeResult<Option<Vec<String>>> {
        if self.cli.tool != "SplitSamByNumberOfReads" {
            return self.cli.customCommandLineValidation(state);
        }
        let opts = self
            .cli
            .options
            .as_ref()
            .ok_or("Missing parsed arguments")?;
        if opts.legacy {
            return Ok(None);
        }
        // Picard prints usage and returns 1 for these validation messages.
        // Reader and writer exceptions must still propagate from doWork.
        Ok(
            SplitSamByNumberOfReads::customCommandLineValidation(opts.split_options()?)
                .err()
                .map(|error| vec![error.to_string()]),
        )
    }

    fn usage(&self) -> NativeResult<String> {
        if self.cli.tool != "SplitSamByNumberOfReads" {
            return self.cli.usage();
        }
        let schema = self.cli.schema.as_ref().ok_or("Missing argument schema")?;
        command_help_for(schema, self.cli.tool, false, Host::Gatk)
    }

    fn doWork(&mut self, state: &CommandLineProgram) -> NativeResult<i32> {
        let options = self
            .cli
            .options
            .as_ref()
            .ok_or("Missing parsed arguments")?;
        let use_jdk = options.flag("USE_JDK_DEFLATER", false);
        let encoder = self.encoder.take().ok_or("Command has already run")?;
        encoder(use_jdk, &mut || {
            self.cli.doWork(state).map_err(|err| err.to_string())
        })
        .map_err(Into::into)
    }
}

/// Validate the modern GATK argument syntax and required Picard options.
/// This path stops before launch, temporary directory setup or tool work.
/// A help or version request parses successfully and returns false.
pub fn validate_gatk_args(tool: &str, args: &[String]) -> Result<bool, String> {
    let entry = crate::tool::find(TOOLS, tool)
        .ok_or_else(|| format!("Missing registry entry for {tool}"))?;
    if entry.route != crate::tool::Route::Native {
        return Err(format!("{tool}: standalone Rust implementation is pending"));
    }
    let schema = ArgSchema::embedded_for(tool).map_err(|e| e.to_string())?;
    let options =
        Options::parse_for(&schema, tool, args, false, Host::Gatk).map_err(|e| e.to_string())?;
    Ok(!options.flag("help", false) && !options.flag("version", false))
}

#[cfg(test)]
mod gatk_validation_tests {
    use super::validate_gatk_args;

    #[test]
    fn validation_parses_operands_without_opening_files() {
        let raw = ["-I", "nonexistent.bam", "-O", "nonexistent-dir/out.bai"].map(str::to_owned);
        assert_eq!(validate_gatk_args("BuildBamIndex", &raw), Ok(true));
        assert!(validate_gatk_args("BuildBamIndex", &["--unknown-option".into()]).is_err());
        assert_eq!(
            validate_gatk_args("BuildBamIndex", &["--help".into()]),
            Ok(false)
        );
    }
}

/// Run a Picard tool from GATK. Pass just the arguments following the tool name.
/// GATK reports a nonzero Picard return separately from an uncaught exception.
pub fn run_gatk(tool: &str, args: &[String]) -> Result<i32, String> {
    run_gatk_with_encoder(tool, args, |_, run| run())
}

/// Scope the caller's encoder around doWork using the parsed USE_JDK_DEFLATER
/// flag. Help, version and parse failures do not initialize an encoder.
pub fn run_gatk_with_encoder(
    tool: &str,
    args: &[String],
    encoder: impl FnOnce(bool, &mut dyn FnMut() -> Result<i32, String>) -> Result<i32, String>,
) -> Result<i32, String> {
    let entry = crate::tool::find(TOOLS, tool)
        .ok_or_else(|| format!("Missing registry entry for {tool}"))?;
    if entry.route != crate::tool::Route::Native {
        return Err(format!("{tool}: standalone Rust implementation is pending"));
    }
    let mut program = GatkProgram {
        cli: CliProgram {
            tool,
            schema: Some(ArgSchema::embedded_for(tool)?),
            options: None,
            prepared: None,
        },
        encoder: Some(encoder),
    };
    let session = ParserSession::gatk();
    let mut state = CommandLineProgram::new(tool, &program, session);
    state
        .instanceMain(&mut program, args)
        .map_err(|err| err.to_string())
}

fn execute(tool: &str, args: &[String]) -> NativeResult<i32> {
    let mut program = CliProgram {
        tool,
        schema: Some(ArgSchema::embedded_for(tool)?),
        options: None,
        prepared: None,
    };
    let mut state = CommandLineProgram::new(tool, &program, ParserSession::environment());
    state.instanceMain(&mut program, args)
}
fn run_tool(
    tool: &str,
    schema: ArgSchema,
    opts: Options,
    state: &CommandLineProgram,
) -> NativeResult<i32> {
    let started = state.started.ok_or("Missing start time")?;
    let policy = state.args.policy.as_str();
    let _script_directory = matches!(
        tool,
        "CollectWgsMetricsWithNonZeroCoverage"
            | "CollectBaseDistributionByCycle"
            | "MeanQualityByCycle"
            | "QualityScoreDistribution"
            | "CollectAlignmentSummaryMetrics"
            | "CollectGcBiasMetrics"
            | "CollectRrbsMetrics"
            | "CollectRnaSeqMetrics"
            | "CollectInsertSizeMetrics"
            | "CollectMultipleMetrics"
    )
    .then(|| {
        rupicard_core::picard::util::r_executor::ScriptDirectory::for_command(opts.all("TMP_DIR"))
    });
    let null_log_level = alignment_options(tool)
        && opts.supplied.contains_key("VERBOSITY")
        && opts.opt("VERBOSITY").is_none();
    let log_error = r#"java.lang.NullPointerException: Cannot invoke "htsjdk.samtools.util.Log$LogLevel.ordinal()" because "htsjdk.samtools.util.Log.globalLogLevel" is null"#;
    if alignment_options(tool) {
        let is_null = |key: &str| opts.supplied.contains_key(key) && opts.opt(key).is_none();
        for key in [
            "CREATE_INDEX",
            "USE_JDK_DEFLATER",
            "USE_JDK_INFLATER",
            "QUIET",
        ] {
            if is_null(key) {
                return Err(format!(r#"java.lang.NullPointerException: Cannot invoke "java.lang.Boolean.booleanValue()" because "this.{key}" is null"#).into());
            }
        }
        if is_null("VALIDATION_STRINGENCY") {
            return Err(
                "java.lang.IllegalArgumentException: null validationStringency not allowed".into(),
            );
        }
        if (matches!(tool, "SortSam" | "CleanSam") && is_null("INPUT"))
            || (tool != "BuildBamIndex" && is_null("OUTPUT"))
            || is_null("METRICS_FILE")
        {
            return Err(
                "java.lang.IllegalArgumentException: Cannot check readability of null file.".into(),
            );
        }
        if is_null("SORT_ORDER") {
            return Err(r#"java.lang.NullPointerException: Cannot invoke "picard.sam.SortSam$SortOrder.getSortOrder()" because "this.SORT_ORDER" is null"#.into());
        }
    }
    // CommandLineProgram unboxes CREATE_INDEX after TMP_DIR setup but
    // before either command begins reading its inputs.
    if vcf_order_command(tool)
        && opts.supplied.contains_key("CREATE_INDEX")
        && opts.opt("CREATE_INDEX").is_none()
    {
        return Err(r#"java.lang.NullPointerException: Cannot invoke "java.lang.Boolean.booleanValue()" because "this.CREATE_INDEX" is null"#.into());
    }
    if standalone_metrics(tool) && (opts.opt("INPUT").is_none() || opts.opt("OUTPUT").is_none()) {
        return Err(
            "java.lang.IllegalArgumentException: Cannot check readability of null file.".into(),
        );
    }
    match tool {
        "BaitDesigner" => return BaitDesigner::doWork(&bait_designer_options(&opts)?),
        "ConvertSequencingArtifactToOxoG" => {
            use rupicard_core::picard::analysis::artifacts::convert_sequencing_artifact_to_oxo_g::ConvertSequencingArtifactToOxoG;
            let arg = |key: &str| opts.opt(key).map(str::to_owned);
            let mut job = ConvertSequencingArtifactToOxoG {
                input_base: arg("INPUT_BASE"),
                pre_adapter_in: arg("PRE_ADAPTER_IN"),
                bait_bias_in: arg("BAIT_BIAS_IN"),
                output_base: arg("OUTPUT_BASE"),
                oxog_out: arg("OXOG_OUT"),
                headers: state.getMetricsFile(),
            };
            if let Some(messages) = job.customCommandLineValidation() {
                return Err(messages.join("\n").into());
            }
            return job.doWork();
        }
        ELC => {
            let mut job = EstimateLibraryComplexity::new();
            // These are java.io.File arguments. A "file:" prefix is literal.
            job.inputs = opts.all("INPUT").to_vec();
            job.output = opts.opt("OUTPUT").map(str::to_owned);
            job.tmp_dirs = opts.all("TMP_DIR").iter().map(Into::into).collect();
            for dir in &job.tmp_dirs {
                let _ = std::fs::create_dir_all(dir);
            }
            // Java unboxes an explicitly null limit only after checking all
            // inputs. Keep that distinct from the heap-based constructor limit.
            let limit = state.args.max_records;
            if let Some(n) = limit {
                job.max_records_in_ram = n;
            }
            job.io = AlignmentIo {
                reference: opts
                    .opt("REFERENCE_SEQUENCE")
                    .map(|raw| -> NativeResult<_> { Ok(std::env::current_dir()?.join(raw)) })
                    .transpose()?,
                policy: policy.to_owned(),
                index: opts.flag("CREATE_INDEX", false),
                md5: opts.flag("CREATE_MD5_FILE", false),
                compression: opts.int("COMPRESSION_LEVEL", 5)?,
                max_records: limit,
                tmp: job.tmp_dirs.last().cloned(),
            };
            job.optical.READ_NAME_REGEX =
                opts.mate_option(tool, "READ_NAME_REGEX").map(str::to_owned);
            job.optical.OPTICAL_DUPLICATE_PIXEL_DISTANCE =
                opts.int("OPTICAL_DUPLICATE_PIXEL_DISTANCE", 100)?;
            job.optical.MAX_OPTICAL_DUPLICATE_SET_SIZE = opts
                .opt("MAX_OPTICAL_DUPLICATE_SET_SIZE")
                .unwrap_or("300000")
                .parse()?;
            job.min_identical_bases = opts.int("MIN_IDENTICAL_BASES", 5)?;
            job.max_diff_rate = parse_native_double(opts.opt("MAX_DIFF_RATE").unwrap_or("0.03"))?;
            job.min_mean_quality = opts.int("MIN_MEAN_QUALITY", 20)?;
            job.max_group_ratio = opts.int("MAX_GROUP_RATIO", 500)?;
            job.max_read_length = opts.int("MAX_READ_LENGTH", 0)?;
            job.min_group_count = opts.int("MIN_GROUP_COUNT", 2)?;
            job.barcode_tag = opts.opt("BARCODE_TAG").map(str::to_owned);
            job.read_one_barcode_tag = opts.opt("READ_ONE_BARCODE_TAG").map(str::to_owned);
            job.read_two_barcode_tag = opts.opt("READ_TWO_BARCODE_TAG").map(str::to_owned);
            if let Some(errors) = job.customCommandLineValidation() {
                return Err(errors.join("\n").into());
            }
            job.headers = state.getMetricsFile();
            return job.doWork();
        }
        MARK_DUPLICATES | MATE_CIGAR | SIMPLE_MATE | UMI_MATE => {
            // MarkDuplicates validates input URLs before opening them, so
            // defer file URI resolution until the reader is actually opened.
            let inputs = opts
                .all("INPUT")
                .iter()
                .map(|s| -> NativeResult<String> {
                    if tool == MARK_DUPLICATES {
                        return Ok(if s.starts_with("file:") || s.contains("://") {
                            s.clone()
                        } else {
                            native_file_name(s)
                        });
                    }
                    Ok(local_path(s)?
                        .into_os_string()
                        .into_string()
                        .map_err(|_| "Non-UTF8 input")?)
                })
                .collect::<NativeResult<Vec<_>>>()?;
            if inputs.is_empty() {
                return Err(
                    "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0"
                        .into(),
                );
            }
            for dir in opts.all("TMP_DIR") {
                let _ = std::fs::create_dir_all(dir);
            }
            let io = AlignmentIo {
                reference: opts
                    .opt("REFERENCE_SEQUENCE")
                    .map(|raw| -> NativeResult<_> {
                        if tool == MARK_DUPLICATES && !raw.contains("://") {
                            return Ok(std::env::current_dir()?.join(native_file_name(raw)));
                        }
                        Ok(std::env::current_dir()?.join(local_path(raw)?))
                    })
                    .transpose()?,
                policy: policy.to_owned(),
                index: opts.flag("CREATE_INDEX", false),
                md5: opts.flag("CREATE_MD5_FILE", false),
                compression: opts.int("COMPRESSION_LEVEL", 5)?,
                max_records: if opts.supplied.contains_key("MAX_RECORDS_IN_RAM") {
                    opts.opt("MAX_RECORDS_IN_RAM").map(str::parse).transpose()?
                } else {
                    Some(500_000)
                },
                tmp: opts.all("TMP_DIR").last().map(Into::into),
            };
            let assume = if opts.flag("ASSUME_SORTED", false) {
                Some("coordinate")
            } else {
                opts.opt("ASSUME_SORT_ORDER")
            };
            let command = opts.command_line(&schema, tool, opts.legacy)?;
            if tool == MATE_CIGAR {
                let option = |key: &str| opts.mate_option(tool, key).map(str::to_owned);
                let mut job = MarkDuplicatesWithMateCigar::default();
                job.shared.inputs = inputs;
                job.shared.reference = io.reference.clone();
                job.shared.stringency = ValidationStringency::valueOf(policy)?;
                job.shared.assume_sort_order = assume.map(FastqToSam::parse_order).transpose()?;
                job.shared.assume_sorted = false;
                job.shared.program_record_id = option("PROGRAM_RECORD_ID");
                job.shared.program_group_name = option("PROGRAM_GROUP_NAME");
                job.shared.program_group_version = option("PROGRAM_GROUP_VERSION");
                job.shared.program_group_command_line = option("PROGRAM_GROUP_COMMAND_LINE");
                job.shared.version = Some(opts.program_version(tool, &command));
                job.headers = metrics_file(&command, started)?;
                job.shared.command_line = Some(command);
                job.io = io;
                job.comments = opts.all("COMMENT").to_vec();
                job.output = opts.req("OUTPUT")?.to_owned();
                job.metrics = opts.req("METRICS_FILE")?.to_owned();
                job.scoring = opts
                    .mate_option(tool, "DUPLICATE_SCORING_STRATEGY")
                    .map(ScoringStrategy::valueOf)
                    .transpose()?;
                job.optical_duplicate_finder = OpticalCommand::command_line_finder(
                    opts.mate_option(tool, "READ_NAME_REGEX"),
                    opts.int("OPTICAL_DUPLICATE_PIXEL_DISTANCE", 100)?,
                    opts.opt("MAX_OPTICAL_DUPLICATE_SET_SIZE")
                        .unwrap_or("300000")
                        .parse()?,
                );
                job.minimum_distance = opts.int("MINIMUM_DISTANCE", -1)?;
                job.block_size = opts.int("BLOCK_SIZE", 100000)?;
                job.skip_pairs_with_no_mate_cigar =
                    opts.flag("SKIP_PAIRS_WITH_NO_MATE_CIGAR", true);
                job.remove_duplicates = opts.flag("REMOVE_DUPLICATES", false);
                job.add_pg_tag_to_reads = opts.flag("ADD_PG_TAG_TO_READS", true);
                job.tmp_dirs = opts.all("TMP_DIR").iter().map(Into::into).collect();
                return job.doWork();
            }
            if tool == MARK_DUPLICATES {
                let option = |key: &str| opts.mate_option(tool, key).map(str::to_owned);
                let mut job = MarkDuplicates::new();
                job.shared.inputs = inputs;
                job.shared.reference = io.reference.clone();
                job.shared.stringency = ValidationStringency::valueOf(policy)?;
                job.shared.assume_sort_order = assume.map(FastqToSam::parse_order).transpose()?;
                job.shared.assume_sorted = false;
                job.shared.program_record_id = option("PROGRAM_RECORD_ID");
                job.shared.program_group_name = option("PROGRAM_GROUP_NAME");
                job.shared.program_group_version = option("PROGRAM_GROUP_VERSION");
                job.shared.program_group_command_line = option("PROGRAM_GROUP_COMMAND_LINE");
                job.shared.version = Some(opts.program_version(tool, &command));
                job.headers = metrics_file(&command, started)?;
                job.shared.command_line = Some(command);
                job.io = io;
                job.comments = opts.all("COMMENT").to_vec();
                job.output = opts.req("OUTPUT")?.to_owned();
                job.metrics = opts.req("METRICS_FILE")?.to_owned();
                job.scoring = opts
                    .mate_option(tool, "DUPLICATE_SCORING_STRATEGY")
                    .map(ScoringStrategy::valueOf)
                    .transpose()?;
                job.optical_duplicate_finder = OpticalCommand::command_line_finder(
                    opts.mate_option(tool, "READ_NAME_REGEX"),
                    opts.int("OPTICAL_DUPLICATE_PIXEL_DISTANCE", 100)?,
                    opts.opt("MAX_OPTICAL_DUPLICATE_SET_SIZE")
                        .unwrap_or("300000")
                        .parse()?,
                );
                job.flow_arguments = MarkDuplicatesForFlowArgumentCollection {
                    FLOW_MODE: opts.flag("FLOW_MODE", false),
                    FLOW_DUP_STRATEGY: opts
                        .mate_option(tool, "FLOW_DUP_STRATEGY")
                        .map(|value| {
                            FlowStrategy::values()
                                .into_iter()
                                .find(|strategy| strategy.name() == value)
                                .ok_or_else(|| format!("Invalid FLOW_DUP_STRATEGY {value}"))
                        })
                        .transpose()?,
                    FLOW_USE_END_IN_UNPAIRED_READS: opts
                        .flag("FLOW_USE_END_IN_UNPAIRED_READS", false),
                    FLOW_USE_UNPAIRED_CLIPPED_END: opts
                        .flag("FLOW_USE_UNPAIRED_CLIPPED_END", false),
                    FLOW_UNPAIRED_END_UNCERTAINTY: opts.int("FLOW_UNPAIRED_END_UNCERTAINTY", 0)?,
                    FLOW_UNPAIRED_START_UNCERTAINTY: opts
                        .int("FLOW_UNPAIRED_START_UNCERTAINTY", 0)?,
                    FLOW_SKIP_FIRST_N_FLOWS: opts.int("FLOW_SKIP_FIRST_N_FLOWS", 0)?,
                    FLOW_Q_IS_KNOWN_END: opts.flag("FLOW_Q_IS_KNOWN_END", false),
                    FLOW_EFFECTIVE_QUALITY_THRESHOLD: opts
                        .int("FLOW_EFFECTIVE_QUALITY_THRESHOLD", 15)?,
                };
                job.barcode_tag = option("BARCODE_TAG");
                job.read_one_barcode_tag = option("READ_ONE_BARCODE_TAG");
                job.read_two_barcode_tag = option("READ_TWO_BARCODE_TAG");
                job.molecular_identifier_tag = option("MOLECULAR_IDENTIFIER_TAG");
                job.tagging_policy = option("TAGGING_POLICY");
                job.duplex_umi = opts.flag("DUPLEX_UMI", false);
                job.remove_duplicates = opts.flag("REMOVE_DUPLICATES", false);
                job.remove_sequencing_duplicates = opts.flag("REMOVE_SEQUENCING_DUPLICATES", false);
                job.clear_dt = opts.flag("CLEAR_DT", true);
                job.tag_duplicate_set_members = opts.flag("TAG_DUPLICATE_SET_MEMBERS", false);
                job.add_pg_tag_to_reads = opts.flag("ADD_PG_TAG_TO_READS", true);
                job.max_file_handles = opts.int("MAX_FILE_HANDLES_FOR_READ_ENDS_MAP", 8000)?;
                job.max_sequences = opts.int("MAX_SEQUENCES_FOR_DISK_READ_ENDS_MAP", 50000)?;
                job.sorting_collection_size_ratio = parse_native_double(
                    opts.opt("SORTING_COLLECTION_SIZE_RATIO").unwrap_or("0.25"),
                )?;
                job.tmp_dirs = opts.all("TMP_DIR").iter().map(Into::into).collect();
                job.max_memory = 1 << 30;
                if null_log_level {
                    job.checkFilesBeforeLogging()?;
                    return Err(log_error.into());
                }
                return job.doWork();
            }
            let mut simple = SimpleMarkDuplicatesWithMateCigar {
                inputs: &inputs,
                output: opts.req("OUTPUT")?,
                metrics: opts.req("METRICS_FILE")?,
                comments: opts.all("COMMENT"),
                io,
                headers: metrics_file(&command, started)?,
                assume,
                scoring: opts.mate_option(tool, "DUPLICATE_SCORING_STRATEGY"),
                remove: opts.flag("REMOVE_DUPLICATES", false),
                program_record_id: opts.mate_option(tool, "PROGRAM_RECORD_ID"),
                regex: opts.mate_option(tool, "READ_NAME_REGEX"),
                distance: opts.int("OPTICAL_DUPLICATE_PIXEL_DISTANCE", 100)?,
                max_set: opts
                    .opt("MAX_OPTICAL_DUPLICATE_SET_SIZE")
                    .unwrap_or("300000")
                    .parse()?,
            };
            if tool == UMI_MATE {
                UmiAwareMarkDuplicatesWithMateCigar {
                    simple,
                    umi_metrics: opts.req("UMI_METRICS_FILE")?,
                    tag: opts.mate_option(tool, "UMI_TAG_NAME"),
                    molecule: opts.opt("MOLECULAR_IDENTIFIER_TAG"),
                    distance: opts.int("MAX_EDIT_DISTANCE_TO_JOIN", 1)?,
                    allow: opts.flag("ALLOW_MISSING_UMIS", false),
                    duplex: opts.flag("DUPLEX_UMI", false),
                }
                .doWork()?;
            } else {
                simple.doWork()?;
            }
        }
        "ConvertHaplotypeDatabaseToVcf" => {
            use rupicard_core::picard::fingerprint::convert_haplotype_database_to_vcf::ConvertHaplotypeDatabaseToVcf;
            let convert = ConvertHaplotypeDatabaseToVcf;
            if convert.requiresReference() {
                opts.req("REFERENCE_SEQUENCE")?;
            }
            return convert.doWork(
                opts.req("INPUT")?,
                opts.req("OUTPUT")?,
                opts.req("REFERENCE_SEQUENCE")?,
            );
        }
        "LiftOverHaplotypeMap" => {
            use rupicard_core::picard::fingerprint::lift_over_haplotype_map::LiftOverHaplotypeMap;
            return LiftOverHaplotypeMap.doWork(
                opts.req("INPUT")?,
                opts.req("OUTPUT")?,
                opts.req("SEQUENCE_DICTIONARY")?,
                opts.req("CHAIN")?,
            );
        }
        "SortGff" => {
            use rupicard_core::picard::annotation::sort_gff::SortGff;
            let tmp_dirs = opts.all("TMP_DIR");
            for dir in tmp_dirs {
                let _ = std::fs::create_dir_all(dir);
            }
            return SortGff::default().doWork(
                opts.req("INPUT")?,
                opts.req("OUTPUT")?,
                opts.opt("SEQUENCE_DICTIONARY"),
                opts.int("nRecordsInMemory", 50_000)?,
                tmp_dirs
                    .last()
                    .map(Into::into)
                    .unwrap_or_else(std::env::temp_dir),
                opts.int("COMPRESSION_LEVEL", 5)?,
            );
        }
        "CheckDuplicateMarking" => {
            let mode = match opts.opt("MODE") {
                Some(raw) => Some(DuplicateMode::parse(raw)?),
                None if opts.supplied.contains_key("MODE") => None,
                None => Some(DuplicateMode::ALL),
            };
            let input = opts.req("INPUT")?;
            let tmp_dirs = opts.all("TMP_DIR");
            for dir in tmp_dirs {
                let _ = std::fs::create_dir_all(dir);
            }
            let io = AlignmentIo {
                reference: opts
                    .opt("REFERENCE_SEQUENCE")
                    .map(|raw| -> NativeResult<_> {
                        Ok(std::env::current_dir()?.join(local_path(raw)?))
                    })
                    .transpose()?,
                policy: policy.to_owned(),
                compression: opts.int("COMPRESSION_LEVEL", 5)?,
                max_records: Some(opts.int("MAX_RECORDS_IN_RAM", 500000)?),
                tmp: tmp_dirs.last().map(Into::into),
                ..AlignmentIo::default()
            };
            return CheckDuplicateMarking::new(
                input,
                opts.opt("OUTPUT"),
                mode,
                io,
                opts.opt("VERBOSITY").unwrap_or("INFO"),
            )
            .doWork();
        }
        "CompareSAMs" => {
            let command = CompareSAMs {
                SAM_FILES: Some(
                    opts.all("SAM_FILES")
                        .iter()
                        .map(|s| Some(CompareSAMs::file(s)))
                        .collect(),
                ),
                OUTPUT: opts.opt("OUTPUT").map(CompareSAMs::file),
                // The CLI resolves PicardHtsPath to a File before doWork.
                // Direct callers may supply a relative File instead.
                REFERENCE_SEQUENCE: opts
                    .opt("REFERENCE_SEQUENCE")
                    .map(|raw| -> NativeResult<_> {
                        Ok(std::env::current_dir()?.join(local_path(raw)?))
                    })
                    .transpose()?,
                samComparisonArgumentCollection: Some(SAMComparisonArgumentCollection {
                    LENIENT_HEADER: opts.flag("LENIENT_HEADER", false),
                    LENIENT_DUP: opts.flag("LENIENT_DUP", false),
                    LENIENT_LOW_MQ_ALIGNMENT: opts.flag("LENIENT_LOW_MQ_ALIGNMENT", false),
                    LENIENT_UNKNOWN_MQ_ALIGNMENT: opts.flag("LENIENT_UNKNOWN_MQ_ALIGNMENT", false),
                    LOW_MQ_THRESHOLD: opts.int("LOW_MQ_THRESHOLD", 3)?,
                    COMPARE_MQ: opts.flag("COMPARE_MQ", false),
                }),
                headers: state.getMetricsFile(),
            };
            return command.doWork().map_err(|e| {
                e.toString()
                    .to_rust_string()
                    .unwrap_or_else(|_| e.class().into())
                    .into()
            });
        }
        "CompareMetrics" => {
            let inputs = opts.all("INPUT");
            if opts.legacy && inputs.len() != 2 {
                if inputs.len() < 2 {
                    return Err("Option 'INPUT' must be specified at least 2 times.".into());
                }
                return Err("Option 'INPUT' cannot be used more than 2 times.".into());
            }
            if inputs.is_empty() {
                return Err("Missing required INPUT".into());
            }
            let mut command = CompareMetrics {
                INPUT: Some(inputs.iter().map(|s| CompareMetrics::file(s)).collect()),
                OUTPUT: opts.opt("OUTPUT").map(CompareMetrics::file),
                OUTPUT_TABLE: opts.opt("OUTPUT_TABLE").map(CompareMetrics::file),
                METRICS_TO_IGNORE: Some(opts.all("METRICS_TO_IGNORE").to_vec()),
                METRICS_NOT_REQUIRED: Some(opts.all("METRICS_NOT_REQUIRED").to_vec()),
                METRIC_ALLOWABLE_RELATIVE_CHANGE: Some(
                    opts.all("METRIC_ALLOWABLE_RELATIVE_CHANGE").to_vec(),
                ),
                IGNORE_HISTOGRAM_DIFFERENCES: opts.flag("IGNORE_HISTOGRAM_DIFFERENCES", false),
                KEY: Some(opts.all("KEY").to_vec()),
                ..Default::default()
            };
            if let Some(errors) = command.customCommandLineValidation().map_err(|e| {
                e.toString()
                    .to_rust_string()
                    .unwrap_or_else(|_| e.class().into())
            })? {
                return Err(errors.join("\n").into());
            }
            command.headers = state.getMetricsFile();
            let code = command.doWork().map_err(|e| {
                e.toString()
                    .to_rust_string()
                    .unwrap_or_else(|_| e.class().into())
            })?;
            if matches!(opts.opt("VERBOSITY").unwrap_or("INFO"), "INFO" | "DEBUG") {
                let status = if code == 0 { "equal" } else { "NOT equal" };
                eprintln!(
                    "{} Metric files {} and {} are {status}",
                    command.metricClassName, inputs[0], inputs[1]
                );
            }
            for line in command.differences {
                eprintln!("{line}");
            }
            return Ok(code);
        }
        "AccumulateQualityYieldMetrics" => {
            AccumulateQualityYieldMetrics::doWork(opts.all("INPUT"), opts.req("OUTPUT")?)?
        }
        "ClusterCrosscheckMetrics" => {
            use rupicard_core::picard::fingerprint::cluster_crosscheck_metrics::ClusterCrosscheckMetrics;
            let mut job = ClusterCrosscheckMetrics {
                INPUT: opts.opt("INPUT").ok_or(if opts.legacy {
                    "ERROR: Option 'INPUT' is required."
                } else {
                    "Argument INPUT was missing: Argument 'INPUT' is required"
                })?,
                OUTPUT: opts.opt("OUTPUT"),
                LOD_THRESHOLD: parse_native_double(opts.opt("LOD_THRESHOLD").unwrap_or("0.0"))?,
                headers: state.getMetricsFile(),
            };
            return job.doWork();
        }
        "CollectIlluminaBasecallingMetrics" => {
            let mut job = CollectIlluminaBasecallingMetrics::new();
            job.basecalls_dir = opts.opt("BASECALLS_DIR").map(str::to_owned);
            job.barcodes_dir = opts.opt("BARCODES_DIR").map(str::to_owned);
            job.lane = opts.opt("LANE").map(str::parse).transpose()?;
            job.input = opts.opt("INPUT").map(str::to_owned);
            job.read_structure = opts.opt("READ_STRUCTURE").map(str::to_owned);
            job.output = opts.opt("OUTPUT").map(str::to_owned);
            job.headers = state.getMetricsFile();
            job.doWork()?;
        }
        "CollectJumpingLibraryMetrics" => {
            let mut collector = CollectJumpingLibraryMetrics {
                inputs: opts.all("INPUT"),
                output: opts.req("OUTPUT")?,
                minimum_mapping_quality: opts.int("MINIMUM_MAPPING_QUALITY", 0)?,
                tail_limit: opts.int("TAIL_LIMIT", 10000)?,
                chimera_kb_min: opts.int("CHIMERA_KB_MIN", 100000)?,
                io: AlignmentIo {
                    policy: policy.into(),
                    reference: opts.opt("REFERENCE_SEQUENCE").map(Into::into),
                    ..Default::default()
                },
                headers: state.getMetricsFile(),
            };
            collector.doWork()?;
        }
        "CollectDuplicateMetrics" => {
            let scan = SinglePassSamProgram {
                input: opts.req("INPUT")?,
                io: AlignmentIo {
                    policy: policy.into(),
                    reference: opts.opt("REFERENCE_SEQUENCE").map(Into::into),
                    ..Default::default()
                },
                assume_sorted: opts.flag("ASSUME_SORTED", true),
                stop_after: opts.opt("STOP_AFTER").unwrap_or("0").parse()?,
            };
            let file = state.getMetricsFile();
            let collector = CollectDuplicateMetrics::new(opts.req("METRICS_FILE")?, &file);
            collector.run_standalone(&scan)?;
        }
        "CollectUmiPrevalenceMetrics" => {
            let input = local_path(opts.req("INPUT")?)?;
            let mut collector = CollectUmiPrevalenceMetrics {
                input: input.to_str().ok_or("Invalid UTF-8 input path")?,
                output: opts.req("OUTPUT")?,
                barcode_tag: opts.opt("BARCODE_TAG").unwrap_or("RX"),
                barcode_bq: opts.opt("BARCODE_BQ").unwrap_or("BQ"),
                minimum_mq: opts.int("MINIMUM_MQ", 30)?,
                minimum_barcode_bq: opts.int("MINIMUM_BARCODE_BQ", 30)?,
                filter_unpaired: opts.flag("FILTER_UNPAIRED_READS", true),
                progress_interval: opts.int("PROGRESS_STEP_INTERVAL", 1000000)?,
                io: AlignmentIo {
                    policy: policy.into(),
                    max_records: Some(opts.int("MAX_RECORDS_IN_RAM", 500000)?),
                    reference: opts.opt("REFERENCE_SEQUENCE").map(Into::into),
                    ..Default::default()
                },
                file: state.getMetricsFile(),
            };
            collector.doWork()?;
        }
        "CollectWgsMetrics" | "CollectRawWgsMetrics" | "CollectWgsMetricsWithNonZeroCoverage" => {
            let initial = if tool == "CollectRawWgsMetrics" {
                CollectRawWgsMetrics::new().base
            } else {
                CollectWgsMetrics::default()
            };
            let wgs=CollectWgsMetrics{
             INPUT:Some(opts.req("INPUT")?.into()),OUTPUT:Some(opts.req("OUTPUT")?.into()),REFERENCE_SEQUENCE:Some(opts.req("REFERENCE_SEQUENCE")?.into()),
             MINIMUM_MAPPING_QUALITY:opts.int("MINIMUM_MAPPING_QUALITY",initial.MINIMUM_MAPPING_QUALITY)?,MINIMUM_BASE_QUALITY:opts.int("MINIMUM_BASE_QUALITY",initial.MINIMUM_BASE_QUALITY)?,
             COVERAGE_CAP:opts.int("COVERAGE_CAP",initial.COVERAGE_CAP)?,LOCUS_ACCUMULATION_CAP:opts.int("LOCUS_ACCUMULATION_CAP",initial.LOCUS_ACCUMULATION_CAP)?,
             STOP_AFTER:opts.opt("STOP_AFTER").unwrap_or("-1").parse()?,INCLUDE_BQ_HISTOGRAM:opts.flag("INCLUDE_BQ_HISTOGRAM",false),
             COUNT_UNPAIRED:opts.flag("COUNT_UNPAIRED",false),SAMPLE_SIZE:opts.int("SAMPLE_SIZE",10000)?,
             THEORETICAL_SENSITIVITY_OUTPUT:opts.opt("THEORETICAL_SENSITIVITY_OUTPUT").map(Into::into),
             ALLELE_FRACTION:opts.all("ALLELE_FRACTION").iter().map(|v|parse_native_double(v)).collect::<NativeResult<_>>()?,
             USE_FAST_ALGORITHM:opts.flag("USE_FAST_ALGORITHM",false),READ_LENGTH:opts.int("READ_LENGTH",150)?,
             intervalArgumentCollection:rupicard_core::picard::analysis::collect_wgs_metrics::CollectWgsMetricsIntervalArgumentCollection{INTERVALS:opts.opt("INTERVALS").map(Into::into)},
             ..initial
         };
            let command = opts.command_line(&schema, tool, opts.legacy)?;
            if tool == "CollectWgsMetricsWithNonZeroCoverage" {
                let job = CollectWgsMetricsWithNonZeroCoverage::from_policy(
                    wgs,
                    opts.opt("CHART_OUTPUT").map(Into::into),
                );
                if let Some(errors) = job.customCommandLineValidation()? {
                    return Err(errors.join("\n").into());
                }
                return job.doWork(&command, started);
            }
            return wgs.doWork(&command, started);
        }
        "CollectMultipleMetrics" => {
            use rupicard_core::picard::analysis::collect_multiple_metrics::{
                CollectMultipleMetrics, Program as Multiple,
            };
            let mut job = CollectMultipleMetrics::default();
            job.use_legacy_parser = opts.legacy;
            job.INPUT = opts.req("INPUT")?.to_owned();
            job.OUTPUT = opts.req("OUTPUT")?.to_owned();
            job.REFERENCE_SEQUENCE = opts.opt("REFERENCE_SEQUENCE").map(str::to_owned);
            job.ASSUME_SORTED = opts.flag("ASSUME_SORTED", true);
            job.STOP_AFTER = opts.int("STOP_AFTER", 0)?;
            job.FILE_EXTENSION = opts.opt("FILE_EXTENSION").map(str::to_owned);
            job.INTERVALS = opts.opt("INTERVALS").map(str::to_owned);
            job.DB_SNP = opts.opt("DB_SNP").map(str::to_owned);
            job.REF_FLAT = opts.opt("REF_FLAT").map(str::to_owned);
            job.INCLUDE_UNPAIRED = opts.flag("INCLUDE_UNPAIRED", false);
            job.DO_NOT_CREATE_PLOTS = opts.flag("DO_NOT_CREATE_PLOTS", false);
            job.IGNORE_SEQUENCE = opts.all("IGNORE_SEQUENCE").to_vec();
            job.EXTRA_ARGUMENT = Some(opts.all("EXTRA_ARGUMENT").to_vec());
            job.PROGRAM = opts
                .all("PROGRAM")
                .iter()
                .map(|s| Multiple::valueOf(s))
                .collect::<NativeResult<_>>()?;
            job.METRIC_ACCUMULATION_LEVEL = opts
                .all("METRIC_ACCUMULATION_LEVEL")
                .iter()
                .map(|v| MetricAccumulationLevel::valueOf(v))
                .collect::<Result<_, _>>()?;
            job.io.policy = policy.to_owned();
            if let Some(errors) = job.customCommandLineValidation()? {
                return Err(errors.join("\n").into());
            }
            job.headers = state.getMetricsFile();
            return job.doWork();
        }
        "CollectBaseDistributionByCycle" | "QualityScoreDistribution" | "MeanQualityByCycle" => {
            let mut scan = SinglePassSamProgram {
                input: opts.req("INPUT")?,
                io: AlignmentIo {
                    policy: policy.into(),
                    ..Default::default()
                },
                assume_sorted: opts.flag("ASSUME_SORTED", true),
                stop_after: opts.opt("STOP_AFTER").unwrap_or("0").parse()?,
            };
            scan.setReferenceSequence(opts.opt("REFERENCE_SEQUENCE"));
            let mut args = SinglePassSamProgram::getOutputArgumentCollection();
            args.output = opts.opt("OUTPUT");
            let common = CycleOutput {
                input: scan.input,
                output: args.getOutputFile().ok_or("Missing required OUTPUT")?,
                chart: opts.opt("CHART_OUTPUT"),
                aligned_only: opts.flag("ALIGNED_READS_ONLY", false),
                pf_only: opts.flag("PF_READS_ONLY", false),
                headers: state.getMetricsFile(),
            };
            match tool {
                "CollectBaseDistributionByCycle" => {
                    let mut job = CollectBaseDistributionByCycle::new(common);
                    if let Some(errors) = job.customCommandLineValidation()? {
                        return Err(errors.join("\n").into());
                    }
                    scan.doWork(&mut job)?;
                }
                "MeanQualityByCycle" => {
                    let mut job = MeanQualityByCycle::new(common);
                    if let Some(errors) = job.customCommandLineValidation()? {
                        return Err(errors.join("\n").into());
                    }
                    scan.doWork(&mut job)?;
                }
                _ => {
                    let mut job =
                        QualityScoreDistribution::new(common, opts.flag("INCLUDE_NO_CALLS", false));
                    if let Some(errors) = job.customCommandLineValidation()? {
                        return Err(errors.join("\n").into());
                    }
                    scan.doWork(&mut job)?;
                }
            }
        }
        "CollectAlignmentSummaryMetrics" => {
            let mut scan = SinglePassSamProgram {
                input: opts.req("INPUT")?,
                io: AlignmentIo {
                    policy: policy.into(),
                    ..Default::default()
                },
                assume_sorted: opts.flag("ASSUME_SORTED", true),
                stop_after: opts.opt("STOP_AFTER").unwrap_or("0").parse()?,
            };
            let mut reference = CollectAlignmentSummaryMetrics::makeReferenceArgumentCollection();
            reference.REFERENCE_SEQUENCE = opts.opt("REFERENCE_SEQUENCE").map(Into::into);
            scan.io.reference = reference.getReferenceFile()?;
            let mut args = SinglePassSamProgram::getOutputArgumentCollection();
            args.output = opts.opt("OUTPUT");
            let mut job=CollectAlignmentSummaryMetrics{
                INPUT:scan.input,
                OUTPUT:args.getOutputFile().ok_or("Missing required OUTPUT")?,
                HISTOGRAM_FILE:opts.opt("HISTOGRAM_FILE"),
                MAX_INSERT_SIZE:opts.opt("MAX_INSERT_SIZE").map(str::parse).transpose()?.unwrap_or_else(||DEFAULT_INSERT_SIZE_LIMIT.load(std::sync::atomic::Ordering::Relaxed)),
                EXPECTED_PAIR_ORIENTATIONS:opts.all("EXPECTED_PAIR_ORIENTATIONS").iter().map(|v|rupicard_core::picard::analysis::collect_alignment_summary_metrics::PairOrientation::valueOf(v)).collect::<Result<_,_>>()?,
                ADAPTER_SEQUENCE:opts.all("ADAPTER_SEQUENCE"),
                METRIC_ACCUMULATION_LEVEL:opts.all("METRIC_ACCUMULATION_LEVEL").iter().map(|v| MetricAccumulationLevel::valueOf(v)).collect::<Result<Vec<_>,_>>()?,
                IS_BISULFITE_SEQUENCED:opts.flag("IS_BISULFITE_SEQUENCED",false),
                COLLECT_ALIGNMENT_INFORMATION:opts.flag("COLLECT_ALIGNMENT_INFORMATION",true),
                collector:None,reference:None,headers:metrics_file(&opts.command_line(&schema,tool,opts.legacy)?,started)?,
            };
            if let Some(errors) = job.customCommandLineValidation()? {
                return Err(errors.join("\n").into());
            }
            scan.doWork(&mut job)?;
        }
        "CollectGcBiasMetrics" => {
            let mut scan = SinglePassSamProgram {
                input: opts.req("INPUT")?,
                io: AlignmentIo {
                    policy: policy.into(),
                    ..Default::default()
                },
                assume_sorted: opts.flag("ASSUME_SORTED", true),
                stop_after: opts.opt("STOP_AFTER").unwrap_or("0").parse()?,
            };
            scan.setReferenceSequence(opts.opt("REFERENCE_SEQUENCE"));
            let mut args = SinglePassSamProgram::getOutputArgumentCollection();
            args.output = opts.opt("OUTPUT");
            let command = opts.command_line(&schema, tool, opts.legacy)?;
            let mut job = CollectGcBiasMetrics {
                OUTPUT: args.getOutputFile().ok_or("Missing required OUTPUT")?,
                CHART_OUTPUT: opts.opt("CHART_OUTPUT"),
                SUMMARY_OUTPUT: opts.req("SUMMARY_OUTPUT")?,
                REFERENCE_SEQUENCE: opts.opt("REFERENCE_SEQUENCE"),
                SCAN_WINDOW_SIZE: opts.int("SCAN_WINDOW_SIZE", 100)?,
                MINIMUM_GENOME_FRACTION: parse_native_double(
                    opts.opt("MINIMUM_GENOME_FRACTION").unwrap_or("1.0E-5"),
                )?,
                METRIC_ACCUMULATION_LEVEL: opts
                    .all("METRIC_ACCUMULATION_LEVEL")
                    .iter()
                    .map(|v| MetricAccumulationLevel::valueOf(v))
                    .collect::<Result<Vec<_>, _>>()?,
                IS_BISULFITE_SEQUENCED: opts.flag("IS_BISULFITE_SEQUENCED", false),
                ALSO_IGNORE_DUPLICATES: opts.flag("ALSO_IGNORE_DUPLICATES", false),
                multiCollector: None,
                reference: None,
                details: metrics_file(&command, started)?,
                summary: metrics_file(&command, started)?,
            };
            if let Some(errors) = job.customCommandLineValidation()? {
                return Err(errors.join("\n").into());
            }
            scan.doWork(&mut job)?;
        }
        "CollectHsMetrics" | "CollectTargetedPcrMetrics" => {
            let hs = tool == "CollectHsMetrics";
            for key in [
                if hs {
                    "BAIT_INTERVALS"
                } else {
                    "AMPLICON_INTERVALS"
                },
                "TARGET_INTERVALS",
                "INPUT",
                "OUTPUT",
            ] {
                if opts.opt(key).is_none() {
                    if opts.legacy && matches!(key, "BAIT_INTERVALS" | "TARGET_INTERVALS") {
                        return Err(format!(
                            "ERROR: Option '{key}' must be specified at least 1 times."
                        )
                        .into());
                    }
                    if opts.legacy {
                        return Err(format!("ERROR: Option '{key}' is required.").into());
                    }
                    return Err(format!(
                        "Argument {key} was missing: Argument '{key}' is required"
                    )
                    .into());
                }
            }
            let defaults = if hs {
                CollectHsMetrics::new().base
            } else {
                PanelOptions::default()
            };
            let base = PanelOptions {
                INPUT: opts.req("INPUT")?.into(),
                OUTPUT: opts.req("OUTPUT")?.into(),
                REFERENCE_SEQUENCE: opts.opt("REFERENCE_SEQUENCE").map(Into::into),
                TARGET_INTERVALS: opts
                    .all("TARGET_INTERVALS")
                    .iter()
                    .map(Into::into)
                    .collect(),
                METRIC_ACCUMULATION_LEVEL: opts
                    .all("METRIC_ACCUMULATION_LEVEL")
                    .iter()
                    .map(|v| MetricAccumulationLevel::valueOf(v))
                    .collect::<Result<Vec<_>, _>>()?,
                PER_TARGET_COVERAGE: opts.opt("PER_TARGET_COVERAGE").map(Into::into),
                PER_BASE_COVERAGE: opts.opt("PER_BASE_COVERAGE").map(Into::into),
                NEAR_DISTANCE: opts.int("NEAR_DISTANCE", defaults.NEAR_DISTANCE)?,
                MINIMUM_MAPPING_QUALITY: opts
                    .int("MINIMUM_MAPPING_QUALITY", defaults.MINIMUM_MAPPING_QUALITY)?,
                MINIMUM_BASE_QUALITY: opts
                    .int("MINIMUM_BASE_QUALITY", defaults.MINIMUM_BASE_QUALITY)?,
                CLIP_OVERLAPPING_READS: opts
                    .flag("CLIP_OVERLAPPING_READS", defaults.CLIP_OVERLAPPING_READS),
                INCLUDE_INDELS: opts.flag("INCLUDE_INDELS", false),
                COVERAGE_CAP: opts.int("COVERAGE_CAP", 200)?,
                SAMPLE_SIZE: opts.int("SAMPLE_SIZE", 10000)?,
                THEORETICAL_SENSITIVITY_OUTPUT: opts
                    .opt("THEORETICAL_SENSITIVITY_OUTPUT")
                    .map(Into::into),
                ALLELE_FRACTION: opts
                    .all("ALLELE_FRACTION")
                    .iter()
                    .map(|v| parse_native_double(v))
                    .collect::<NativeResult<_>>()?,
                policy: policy.into(),
            };
            let job: Box<dyn CollectTargetedMetrics> = if hs {
                Box::new(CollectHsMetrics {
                    base,
                    BAIT_INTERVALS: opts.all("BAIT_INTERVALS").iter().map(Into::into).collect(),
                    BAIT_SET_NAME: opts.opt("BAIT_SET_NAME").map(str::to_owned),
                })
            } else {
                Box::new(CollectTargetedPcrMetrics {
                    base,
                    AMPLICON_INTERVALS: opts.req("AMPLICON_INTERVALS")?.into(),
                    CUSTOM_AMPLICON_SET_NAME: opts
                        .opt("CUSTOM_AMPLICON_SET_NAME")
                        .map(str::to_owned),
                })
            };
            if let Some(errors) = job.customCommandLineValidation() {
                return Err(errors.join("\n").into());
            }
            return job.doWork(&opts.command_line(&schema, tool, opts.legacy)?, started);
        }
        "CollectRrbsMetrics" => {
            for key in ["INPUT", "METRICS_FILE_PREFIX", "REFERENCE"] {
                if opts.opt(key).is_none() {
                    return Err(format!("ERROR: Option '{key}' is required.").into());
                }
            }
            let mut reference = CollectRrbsMetrics::makeReferenceArgumentCollection();
            reference.REFERENCE = opts.opt("REFERENCE").map(Into::into);
            let command = opts.command_line(&schema, tool, opts.legacy)?;
            let mut job = CollectRrbsMetrics {
                INPUT: opts.req("INPUT")?,
                METRICS_FILE_PREFIX: opts.req("METRICS_FILE_PREFIX")?.to_owned(),
                REFERENCE_SEQUENCE: reference
                    .getReferenceFile()?
                    .ok_or("Missing required REFERENCE")?,
                MINIMUM_READ_LENGTH: opts.int("MINIMUM_READ_LENGTH", 5)?,
                C_QUALITY_THRESHOLD: opts.int("C_QUALITY_THRESHOLD", 20)?,
                NEXT_BASE_QUALITY_THRESHOLD: opts.int("NEXT_BASE_QUALITY_THRESHOLD", 10)?,
                MAX_MISMATCH_RATE: parse_native_double(
                    opts.opt("MAX_MISMATCH_RATE").unwrap_or("0.1"),
                )?,
                SEQUENCE_NAMES: opts.all("SEQUENCE_NAMES"),
                ASSUME_SORTED: opts.flag("ASSUME_SORTED", false),
                METRIC_ACCUMULATION_LEVEL: opts
                    .all("METRIC_ACCUMULATION_LEVEL")
                    .iter()
                    .map(|v| MetricAccumulationLevel::valueOf(v))
                    .collect::<Result<Vec<_>, _>>()?,
                DO_NOT_CREATE_PLOTS: opts.flag("DO_NOT_CREATE_PLOTS", false),
                policy,
                details: metrics_file(&command, started)?,
                summary: metrics_file(&command, started)?,
            };
            if let Some(errors) = job.customCommandLineValidation()? {
                return Err(errors.join("\n").into());
            }
            job.doWork()?;
        }
        "CollectInsertSizeMetrics" => {
            let mut scan = SinglePassSamProgram {
                input: opts.req("INPUT")?,
                io: AlignmentIo {
                    policy: policy.into(),
                    ..Default::default()
                },
                assume_sorted: opts.flag("ASSUME_SORTED", true),
                stop_after: opts.opt("STOP_AFTER").unwrap_or("0").parse()?,
            };
            scan.setReferenceSequence(opts.opt("REFERENCE_SEQUENCE"));
            let mut args = SinglePassSamProgram::getOutputArgumentCollection();
            args.output = opts.opt("OUTPUT");
            let mut job = CollectInsertSizeMetrics {
                INPUT: scan.input,
                OUTPUT: args.getOutputFile().ok_or("Missing required OUTPUT")?,
                Histogram_FILE: opts.opt("Histogram_FILE"),
                DEVIATIONS: parse_native_double(opts.opt("DEVIATIONS").unwrap_or("10.0"))?,
                HISTOGRAM_WIDTH: opts.opt("HISTOGRAM_WIDTH").map(str::parse).transpose()?,
                MIN_HISTOGRAM_WIDTH: opts
                    .opt("MIN_HISTOGRAM_WIDTH")
                    .map(str::parse)
                    .transpose()?,
                MINIMUM_PCT: opts.opt("MINIMUM_PCT").unwrap_or("0.05").parse::<f32>()?,
                METRIC_ACCUMULATION_LEVEL: opts
                    .all("METRIC_ACCUMULATION_LEVEL")
                    .iter()
                    .map(|v| MetricAccumulationLevel::valueOf(v))
                    .collect::<Result<Vec<_>, _>>()?,
                INCLUDE_DUPLICATES: opts.flag("INCLUDE_DUPLICATES", false),
                multiCollector: None,
                headers: state.getMetricsFile(),
            };
            if let Some(errors) = job.customCommandLineValidation()? {
                return Err(errors.join("\n").into());
            }
            scan.doWork(&mut job)?;
        }
        "RevertSam" => {
            use rupicard_core::picard::sam::revert_sam::{FileType, RevertSam};
            let input = opts.opt("INPUT").ok_or(if opts.legacy {
                "ERROR: Option 'INPUT' is required."
            } else {
                "Argument INPUT was missing: Argument 'INPUT' is required"
            })?;
            let output = opts.opt("OUTPUT").map(local_path).transpose()?;
            let output_map = opts.opt("OUTPUT_MAP").map(local_path).transpose()?;
            if output.is_some() && output_map.is_some() {
                return Err(if opts.legacy {
                    "ERROR: Option 'OUTPUT' cannot be used in conjunction with option(s) OUTPUT_MAP"
                } else {
                    "Argument 'OUTPUT' cannot be used in conjunction with argument(s) OUTPUT_MAP"
                }
                .into());
            }
            if output.is_none() && output_map.is_none() {
                return Err(if opts.legacy{"ERROR: Option 'OUTPUT' is required unless any of [OUTPUT_MAP] are specified."}else{"Argument OUTPUT was missing: Argument 'OUTPUT' is required unless one of {[OUTPUT_MAP]} are provided"}.into());
            }
            let io = AlignmentIo {
                reference: opts.opt("REFERENCE_SEQUENCE").map(local_path).transpose()?,
                policy: policy.to_owned(),
                index: opts.flag("CREATE_INDEX", false),
                md5: opts.flag("CREATE_MD5_FILE", false),
                compression: opts.int("COMPRESSION_LEVEL", 5)?,
                max_records: Some(opts.int("MAX_RECORDS_IN_RAM", 500000)?),
                tmp: opts.all("TMP_DIR").last().map(Into::into),
            };
            if let Some(dir) = &io.tmp {
                let _ = std::fs::create_dir_all(dir);
            }
            let tags = |key: &str| {
                let mut tags = Vec::new();
                for s in opts.all(key) {
                    if !tags.contains(&s.as_str()) {
                        tags.push(s.as_str());
                    }
                }
                tags
            };
            let so = opts.opt("SORT_ORDER").unwrap_or("queryname");
            let mut job = RevertSam {
                io,
                input: local_path(input)?,
                output,
                output_map,
                split: opts.flag("OUTPUT_BY_READGROUP", false),
                clips: opts.flag("RESTORE_HARDCLIPS", true),
                file_type: FileType::new(
                    opts.opt("OUTPUT_BY_READGROUP_FILE_FORMAT")
                        .unwrap_or("dynamic"),
                )?,
                order: FastqToSam::parse_order(so)
                    .map_err(|_| format!("ERROR: '{so}' is not a valid value for SortOrder."))?,
                restore: opts.flag("RESTORE_ORIGINAL_QUALITIES", true),
                dedup: opts.flag("REMOVE_DUPLICATE_INFORMATION", true),
                unmap: opts.flag("REMOVE_ALIGNMENT_INFORMATION", true),
                clear: opts.all("ATTRIBUTE_TO_CLEAR"),
                reverse: tags("ATTRIBUTE_TO_REVERSE"),
                complement: tags("ATTRIBUTE_TO_REVERSE_COMPLEMENT"),
                sanitizing: opts.flag("SANITIZE", false),
                keep_first: opts.flag("KEEP_FIRST_DUPLICATE", false),
                max_discard: parse_native_double(
                    opts.opt("MAX_DISCARD_FRACTION").unwrap_or("0.01"),
                )?,
                sample: opts.opt("SAMPLE_ALIAS"),
                library: opts.opt("LIBRARY_NAME"),
                warnings: 0,
            };
            if let Some(errors) = job.customCommandLineValidation()? {
                return Err(errors.join("\n").into());
            }
            return job.doWork();
        }
        "CollectOxoGMetrics" => {
            use rupicard_core::picard::analysis::collect_oxo_g_metrics::CollectOxoGMetrics;
            if CollectOxoGMetrics::requiresReference() && opts.opt("REFERENCE_SEQUENCE").is_none() {
                return Err("ERROR: Option 'REFERENCE_SEQUENCE' is required.".into());
            }
            let mut job = CollectOxoGMetrics {
                input: opts.req("INPUT")?,
                output: opts.req("OUTPUT")?,
                reference: opts.req("REFERENCE_SEQUENCE")?,
                policy,
                intervals: opts.opt("INTERVALS"),
                db_snp: opts.opt("DB_SNP"),
                min_q: opts.int("MINIMUM_QUALITY_SCORE", 20)?,
                min_mq: opts.int("MINIMUM_MAPPING_QUALITY", 30)?,
                min_insert: opts.int("MINIMUM_INSERT_SIZE", 60)?,
                max_insert: opts.int("MAXIMUM_INSERT_SIZE", 600)?,
                include_non_pf: opts.flag("INCLUDE_NON_PF_READS", true),
                use_oq: opts.flag("USE_OQ", true),
                size: opts.int("CONTEXT_SIZE", 1)?,
                contexts: CollectOxoGMetrics::ordered_contexts(opts.all("CONTEXTS")),
                stop_after: opts.int("STOP_AFTER", i32::MAX)?,
                headers: state.getMetricsFile(),
            };
            if let Some(messages) = job.customCommandLineValidation() {
                return Err(messages.join("\n").into());
            }
            return job.doWork();
        }
        "CollectSequencingArtifactMetrics" => {
            use rupicard_core::picard::analysis::artifacts::collect_sequencing_artifact_metrics::{
                ArtifactOptions, CollectSequencingArtifactMetrics,
            };
            let mut scan = SinglePassSamProgram {
                input: opts.req("INPUT")?,
                io: AlignmentIo {
                    policy: policy.into(),
                    ..Default::default()
                },
                assume_sorted: opts.flag("ASSUME_SORTED", true),
                stop_after: opts.opt("STOP_AFTER").unwrap_or("0").parse()?,
            };
            if CollectSequencingArtifactMetrics::requiresReference()
                && opts.opt("REFERENCE_SEQUENCE").is_none()
            {
                return Err("ERROR: Option 'REFERENCE_SEQUENCE' is required.".into());
            }
            scan.setReferenceSequence(opts.opt("REFERENCE_SEQUENCE"));
            let options = ArtifactOptions {
                output: opts.req("OUTPUT")?,
                intervals: opts.opt("INTERVALS"),
                db_snp: opts.opt("DB_SNP"),
                min_quality: opts.int("MINIMUM_QUALITY_SCORE", 20)?,
                min_mapping: opts.int("MINIMUM_MAPPING_QUALITY", 30)?,
                min_insert: opts.int("MINIMUM_INSERT_SIZE", 60)?,
                max_insert: opts.int("MAXIMUM_INSERT_SIZE", 600)?,
                unpaired: opts.flag("INCLUDE_UNPAIRED", false),
                duplicates: opts.flag("INCLUDE_DUPLICATES", false),
                include_non_pf: opts.flag("INCLUDE_NON_PF_READS", false),
                tandem: opts.flag("TANDEM_READS", false),
                use_oq: opts.flag("USE_OQ", true),
                size: opts.int("CONTEXT_SIZE", 1)?,
                contexts: CollectSequencingArtifactMetrics::ordered_contexts(
                    opts.all("CONTEXTS_TO_PRINT"),
                ),
                extension: opts.opt("FILE_EXTENSION").unwrap_or(""),
            };
            let intervals = std::cell::OnceCell::new();
            let mut job =
                CollectSequencingArtifactMetrics::new(options, state.getMetricsFile(), &intervals);
            if let Some(messages) = job.customCommandLineValidation() {
                return Err(messages.join("\n").into());
            }
            job.scan(&scan)?;
        }
        "CollectQualityYieldMetrics" => {
            let mut scan = SinglePassSamProgram {
                input: opts.req("INPUT")?,
                io: AlignmentIo {
                    policy: policy.into(),
                    ..Default::default()
                },
                assume_sorted: opts.flag("ASSUME_SORTED", true),
                stop_after: opts.opt("STOP_AFTER").unwrap_or("0").parse()?,
            };
            scan.setReferenceSequence(opts.opt("REFERENCE_SEQUENCE"));
            let mut args = SinglePassSamProgram::getOutputArgumentCollection();
            args.output = opts.opt("OUTPUT");
            let mut collector = CollectQualityYieldMetrics {
                output: args.getOutputFile().ok_or("Missing required OUTPUT")?,
                headers: state.getMetricsFile(),
                original: opts.flag("USE_ORIGINAL_QUALITIES", true),
                secondary: opts.flag("INCLUDE_SECONDARY_ALIGNMENTS", false),
                supplementary: opts.flag("INCLUDE_SUPPLEMENTAL_ALIGNMENTS", false),
                flow: opts.flag("FLOW_MODE", false),
                collector: None,
            };
            scan.doWork(&mut collector)?;
        }
        "CollectQualityYieldMetricsSNVQ" => {
            let mut scan = SinglePassSamProgram {
                input: opts.req("INPUT")?,
                io: AlignmentIo {
                    policy: policy.into(),
                    ..Default::default()
                },
                assume_sorted: opts.flag("ASSUME_SORTED", true),
                stop_after: opts.opt("STOP_AFTER").unwrap_or("0").parse()?,
            };
            scan.setReferenceSequence(opts.opt("REFERENCE_SEQUENCE"));
            let mut args = SinglePassSamProgram::getOutputArgumentCollection();
            args.output = opts.opt("OUTPUT");
            let mut collector = CollectQualityYieldMetricsSNVQ {
                output: args.getOutputFile().ok_or("Missing required OUTPUT")?,
                headers: state.getMetricsFile(),
                alternate: opts.opt("ALTERNATE_QUALITY_ATTRIBUTE").map(str::to_owned),
                secondary: opts.flag("INCLUDE_SECONDARY_ALIGNMENTS", false),
                supplementary: opts.flag("INCLUDE_SUPPLEMENTAL_ALIGNMENTS", false),
                histogram: opts.flag("INCLUDE_BQ_HISTOGRAM", false),
                collector: None,
            };
            collector.run_single_pass(&scan)?;
        }
        "CollectQualityYieldMetricsFlow" => {
            let mut scan = SinglePassSamProgram {
                input: opts.req("INPUT")?,
                io: AlignmentIo {
                    policy: policy.into(),
                    ..Default::default()
                },
                assume_sorted: opts.flag("ASSUME_SORTED", true),
                stop_after: opts.opt("STOP_AFTER").unwrap_or("0").parse()?,
            };
            scan.setReferenceSequence(opts.opt("REFERENCE_SEQUENCE"));
            let mut args = SinglePassSamProgram::getOutputArgumentCollection();
            args.output = opts.opt("OUTPUT");
            let mut collector = CollectQualityYieldMetricsFlow {
                output: args.getOutputFile().ok_or("Missing required OUTPUT")?,
                headers: state.getMetricsFile(),
                args: FlowBasedArgumentCollection {
                    ignore_t0_tag: opts.flag("flow-ignore-t0-tag", false),
                    filling_value: parse_native_double(
                        opts.opt("flow-fill-empty-bins-value").unwrap_or("0"),
                    )?,
                },
                secondary: opts.flag("INCLUDE_SECONDARY_ALIGNMENTS", false),
                supplementary: opts.flag("INCLUDE_SUPPLEMENTAL_ALIGNMENTS", false),
                histogram: opts.flag("INCLUDE_BQ_HISTOGRAM", false),
                collector: None,
            };
            scan.doWork(&mut collector)?;
        }
        "FifoBuffer" => {
            let mut fifo = rupicard_core::picard::util::fifo_buffer::FifoBuffer::new();
            fifo.buffer_size = opts.int("BUFFER_SIZE", fifo.buffer_size)?;
            fifo.io_size = opts.int("IO_SIZE", fifo.io_size)?;
            fifo.debug_frequency = opts.int("DEBUG_FREQUENCY", fifo.debug_frequency)?;
            if matches!(opts.opt("VERBOSITY"), Some("WARNING" | "ERROR")) {
                fifo.debug_frequency = 0;
            }
            fifo.name = opts.opt("NAME").map(String::from);
            return fifo.doWork();
        }
        "CheckIlluminaDirectory" => {
            for field in ["BASECALLS_DIR", "READ_STRUCTURE", "LANES"] {
                if opts.opt(field).is_none() {
                    let msg = if !opts.legacy {
                        format!("Argument {field} was missing: Argument '{field}' is required")
                    } else if field == "LANES" {
                        "Option 'LANES' must be specified at least 1 times.".into()
                    } else {
                        format!("Option '{field}' is required.")
                    };
                    return Err(msg.into());
                }
            }
            let ints = |key: &str| {
                opts.all(key)
                    .iter()
                    .map(|s| s.parse::<i32>())
                    .collect::<Result<Vec<_>, _>>()
            };
            let flag = |key: &str| {
                (!opts.supplied.contains_key(key) || opts.opt(key).is_some())
                    .then(|| opts.flag(key, false))
            };
            let mut cmd = CheckIlluminaDirectory {
                BASECALLS_DIR: opts.req("BASECALLS_DIR")?.into(),
                READ_STRUCTURE: opts.req("READ_STRUCTURE")?.to_owned(),
                LANES: ints("LANES")?,
                TILE_NUMBERS: ints("TILE_NUMBERS")?,
                DATA_TYPES: IlluminaDataType::VALUES
                    .into_iter()
                    .filter(|v| opts.all("DATA_TYPES").iter().any(|s| s == v.name()))
                    .collect(),
                FAKE_FILES: flag("FAKE_FILES"),
                LINK_LOCS: flag("LINK_LOCS"),
            };
            if let Some(messages) = cmd.customCommandLineValidation()? {
                return Err(messages.join("\n").into());
            }
            return Ok(cmd.doWork()?);
        }
        "CollectIlluminaLaneMetrics" => {
            for key in ["RUN_DIRECTORY", "OUTPUT_DIRECTORY", "OUTPUT_PREFIX"] {
                if opts.opt(key).is_none() {
                    let message = if opts.legacy {
                        format!("Option '{key}' is required.")
                    } else {
                        format!("Argument {key} was missing: Argument '{key}' is required")
                    };
                    return Err(message.into());
                }
            }
            let mut job = CollectIlluminaLaneMetrics {
                RUN_DIRECTORY: opts.req("RUN_DIRECTORY")?.into(),
                OUTPUT_DIRECTORY: opts.req("OUTPUT_DIRECTORY")?.into(),
                OUTPUT_PREFIX: opts.req("OUTPUT_PREFIX")?.to_owned(),
                FILE_EXTENSION: opts.opt("FILE_EXTENSION").map(str::to_owned),
                READ_STRUCTURE: opts
                    .opt("READ_STRUCTURE")
                    .map(|s| ReadStructure::parse(Some(s)))
                    .transpose()?,
                VALIDATION_STRINGENCY: validation_policy(policy)?,
                headers: state.getMetricsFile(),
            };
            return job.doWork();
        }
        ADAPTER_COMMAND => {
            for key in ["INPUT", "METRICS"] {
                if opts.opt(key).is_none() {
                    return Err(if opts.legacy {
                        format!("Option '{key}' is required.")
                    } else {
                        format!("Argument {key} was missing: Argument '{key}' is required")
                    }
                    .into());
                }
            }
            let values = IlluminaAdapterPair::values();
            let adapters = opts
                .all("ADAPTERS")
                .iter()
                .map(|name| {
                    values
                        .iter()
                        .find(|v| v.name() == name)
                        .copied()
                        .ok_or_else(|| {
                            format!("'{name}' is not a valid value for IlluminaAdapterPair.")
                        })
                })
                .collect::<Result<Vec<_>, _>>()?;
            let mut command = MarkIlluminaAdapters {
                INPUT: opts.req("INPUT")?.to_owned(),
                OUTPUT: opts.opt("OUTPUT").map(str::to_owned),
                METRICS: opts.req("METRICS")?.to_owned(),
                MIN_MATCH_BASES_SE: opts.int("MIN_MATCH_BASES_SE", 12)?,
                MIN_MATCH_BASES_PE: opts.int("MIN_MATCH_BASES_PE", 6)?,
                MAX_ERROR_RATE_SE: parse_native_double(
                    opts.opt("MAX_ERROR_RATE_SE").unwrap_or("0.1"),
                )?,
                MAX_ERROR_RATE_PE: parse_native_double(
                    opts.opt("MAX_ERROR_RATE_PE").unwrap_or("0.1"),
                )?,
                PAIRED_RUN: opts
                    .opt("PAIRED_RUN")
                    .map(|s| s.eq_ignore_ascii_case("true")),
                ADAPTERS: adapters,
                FIVE_PRIME_ADAPTER: opts.opt("FIVE_PRIME_ADAPTER").map(str::to_owned),
                THREE_PRIME_ADAPTER: opts.opt("THREE_PRIME_ADAPTER").map(str::to_owned),
                ADAPTER_TRUNCATION_LENGTH: opts.int("ADAPTER_TRUNCATION_LENGTH", 30)?,
                PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN: opts
                    .int("PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN", 100)?,
                NUM_ADAPTERS_TO_KEEP: opts.int("NUM_ADAPTERS_TO_KEEP", 1)?,
                headers: state.getMetricsFile(),
                io: AlignmentIo {
                    reference: opts.opt("REFERENCE_SEQUENCE").map(Into::into),
                    policy: policy.to_owned(),
                    index: opts.flag("CREATE_INDEX", false),
                    md5: opts.flag("CREATE_MD5_FILE", false),
                    compression: opts.int("COMPRESSION_LEVEL", 5)?,
                    max_records: Some(opts.int("MAX_RECORDS_IN_RAM", 500000)?),
                    tmp: opts.all("TMP_DIR").last().map(Into::into),
                },
            };
            if let Some(messages) = command.customCommandLineValidation() {
                return Err(messages.join("\n").into());
            }
            return command.doWork();
        }
        EXTRACT_COMMAND => {
            let barcode_file = opts.opt("BARCODE_FILE");
            let barcodes = opts.all("BARCODE");
            if barcode_file.is_none() && barcodes.is_empty() {
                return Err(if opts.legacy{"Option 'BARCODE_FILE' is required unless any of [BARCODE] are specified."}else{"Argument BARCODE_FILE was missing: Argument 'BARCODE_FILE' is required unless one of {[BARCODE]} are provided"}.into());
            }
            if barcode_file.is_some() && !barcodes.is_empty() {
                return Err(if opts.legacy {
                    "Option 'BARCODE_FILE' cannot be used in conjunction with option(s) BARCODE"
                } else {
                    "Argument 'BARCODE_FILE' cannot be used in conjunction with argument(s) BARCODE"
                }
                .into());
            }
            for key in ["READ_STRUCTURE", "BASECALLS_DIR"] {
                if !opts.legacy && opts.all("LANE").is_empty() {
                    return Err("Argument LANE was missing: Argument 'LANE' is required".into());
                }
                if opts.opt(key).is_none() {
                    return Err(if opts.legacy {
                        format!("Option '{key}' is required.")
                    } else {
                        format!("Argument {key} was missing: Argument '{key}' is required")
                    }
                    .into());
                }
            }
            let mut cmd = ExtractIlluminaBarcodes::new();
            cmd.BARCODE_FILE = barcode_file.map(str::to_owned);
            cmd.BARCODE = barcodes.to_vec();
            cmd.NUM_PROCESSORS = opts.int("NUM_PROCESSORS", 1)?;
            cmd.OUTPUT_DIR = opts.opt("OUTPUT_DIR").map(str::to_owned);
            configure_barcodes(&opts, &mut cmd.base)?;
            if let Some(messages) = cmd.customCommandLineValidation()? {
                return Err(messages.join("\n").into());
            }
            cmd.base.headers = state.getMetricsFile();
            return cmd.doWork();
        }
        HISEQ_COMMAND => {
            let mut command = opts.hiseq.ok_or("Missing validated HiSeq arguments")?;
            command.headers = state.getMetricsFile();
            return command.doWork();
        }
        SAM_ERROR => {
            for key in ["INPUT", "OUTPUT", "REFERENCE_SEQUENCE"] {
                if opts.opt(key).is_none() {
                    return Err(if opts.legacy {
                        format!("Option '{key}' is required.")
                    } else {
                        format!("Argument {key} was missing: Argument '{key}' is required")
                    }
                    .into());
                }
            }
            let mut c = CollectSamErrorMetrics::default();
            c.INPUT = opts.req("INPUT")?.into();
            c.OUTPUT = opts.req("OUTPUT")?.into();
            c.REFERENCE_SEQUENCE = opts.opt("REFERENCE_SEQUENCE").map(Into::into);
            c.ERROR_METRICS = opts.all("ERROR_METRICS").to_vec();
            c.ERROR_VALUE = opts
                .opt("ERROR_VALUE")
                .map(|v| {
                    ErrorType::valueOf(Some(v))
                        .map_err(|_| format!("'{v}' is not a valid value for ErrorType."))
                })
                .transpose()?;
            c.STRATIFIER_VALUE = opts
                .opt("STRATIFIER_VALUE")
                .map(|v| {
                    Stratifier::valueOf(v)
                        .map_err(|_| format!("'{v}' is not a valid value for Stratifier."))
                })
                .transpose()?;
            c.VCF = opts.opt("VCF").map(Into::into);
            c.INTERVALS = opts.all("INTERVALS").to_vec();
            c.MIN_MAPPING_Q = opts.int("MIN_MAPPING_Q", 20)?;
            c.MIN_BASE_Q = opts.int("MIN_BASE_Q", 20)?;
            c.PRIOR_Q = opts.int("PRIOR_Q", 30)?;
            c.MAX_LOCI = opts.opt("MAX_LOCI").unwrap_or("0").parse()?;
            c.LONG_HOMOPOLYMER = opts.int("LONG_HOMOPOLYMER", 6)?;
            c.LOCATION_BIN_SIZE = opts.int("LOCATION_BIN_SIZE", 2500)?;
            c.PROBABILITY = parse_native_double(opts.opt("PROBABILITY").unwrap_or("1"))?;
            c.PROGRESS_STEP_INTERVAL = opts.int("PROGRESS_STEP_INTERVAL", 100000)?;
            c.INTERVAL_ITERATOR = opts.flag("INTERVAL_ITERATOR", false);
            c.FILE_EXTENSION = opts.opt("FILE_EXTENSION").unwrap_or_default().into();
            if let Some(messages) = c.customCommandLineValidation() {
                return Err(messages.join("\n").into());
            }
            c.headers = state.getMetricsFile();
            return c.doWork();
        }
        "CheckTerminatorBlock" => return run_check(opts.req("INPUT")?),
        "NormalizeFasta" => NormalizeFasta::doWork(
            opts.req("INPUT")?,
            opts.req("OUTPUT")?,
            opts.flag("TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE", false),
            opts.int("LINE_LENGTH", 100)?,
        )?,
        "NonNFastaSize" => NonNFastaSize::doWork(
            opts.req("INPUT")?,
            opts.req("OUTPUT")?,
            opts.opt("INTERVALS"),
        )?,
        "ExtractSequences" => ExtractSequences::doWork(
            opts.req("INTERVAL_LIST")?,
            opts.req("OUTPUT")?,
            opts.req("REFERENCE_SEQUENCE")?,
            opts.int("LINE_LENGTH", 80)?,
        )?,
        "BuildBamIndex" => {
            let raw=opts.opt("INPUT").ok_or(r#"java.lang.NullPointerException: Cannot invoke "picard.nio.PicardHtsPath.toPath()" because "this.INPUT" is null"#)?;
            BuildBamIndex::doWork(
                raw,
                opts.opt("OUTPUT"),
                opts.opt("REFERENCE_SEQUENCE"),
                policy,
            )?;
            // The success message is logged after BAMIndexer has closed the index.
            if null_log_level {
                return Err(log_error.into());
            }
        }
        "ScatterIntervalsByNs" => ScatterIntervalsByNs::doWork(
            opts.req("REFERENCE")?,
            opts.req("OUTPUT")?,
            opts.opt("OUTPUT_TYPE").unwrap_or("BOTH"),
            opts.int("MAX_TO_MERGE", 1)?,
        )?,
        "IntervalListTools" => {
            let job = IntervalListTools {
                input: opts.all("INPUT"),
                second_input: opts.all("SECOND_INPUT"),
                output: opts.opt("OUTPUT"),
                count_output: opts.opt("COUNT_OUTPUT"),
                padding: opts.int("PADDING", 0)?,
                unique: opts.flag("UNIQUE", false),
                dont_merge_abutting: opts.flag("DONT_MERGE_ABUTTING", false),
                sort: opts.flag("SORT", true),
                action: Action::parse(opts.opt("ACTION").unwrap_or("CONCAT"))?,
                comments: opts.all("COMMENT"),
                scatter_count: opts.int("SCATTER_COUNT", 1)?,
                scatter_content: opts.opt("SCATTER_CONTENT").map(str::parse).transpose()?,
                include_filtered: opts.flag("INCLUDE_FILTERED", false),
                band: opts.int("BREAK_BANDS_AT_MULTIPLES_OF", 0)?,
                mode: IntervalListScatterMode::parse(
                    opts.opt("SUBDIVISION_MODE")
                        .unwrap_or("INTERVAL_SUBDIVISION"),
                )?,
                invert: opts.flag("INVERT", false),
                output_value: opts.opt("OUTPUT_VALUE").unwrap_or("NONE"),
                command_line: opts.interval_command_line(&schema, opts.legacy)?,
            };
            job.doWork()?;
        }
        "LiftOverIntervalList" => {
            return LiftOverIntervalList {
                input: opts.req("INPUT")?,
                output: opts.req("OUTPUT")?,
                sequence_dictionary: opts.req("SEQUENCE_DICTIONARY")?,
                chain: opts.req("CHAIN")?,
                min_liftover_pct: opts
                    .opt("MIN_LIFTOVER_PCT")
                    .map(parse_native_double)
                    .transpose()?
                    .unwrap_or(LiftOverIntervalList::DEFAULT_MIN_MATCH),
                reject: opts.opt("REJECT"),
            }
            .doWork();
        }
        "CreateBafRegressMetricsFile" => {
            return CreateBafRegressMetricsFile::doWork(
                opts.req("INPUT")?,
                opts.req("OUTPUT")?,
                &state.getMetricsFile(),
            );
        }
        "CreateVerifyIDIntensityContaminationMetricsFile" => {
            return CreateVerifyIDIntensityContaminationMetricsFile::doWork(
                opts.req("INPUT")?,
                opts.req("OUTPUT")?,
                &state.getMetricsFile(),
            );
        }
        "CombineGenotypingArrayVcfs" => {
            return CombineGenotypingArrayVcfs::new().doWork(
                opts.all("INPUT"),
                opts.req("OUTPUT")?,
                opts.flag("CREATE_INDEX", true),
            );
        }
        "BamToBfq" => {
            let input = opts.req("INPUT")?;
            let dir = opts.req("ANALYSIS_DIR")?;
            let present = |key| opts.opt(key).is_some();
            if present("OUTPUT_FILE_PREFIX") {
                if present("FLOWCELL_BARCODE") || present("LANE") {
                    return Err(
                        "OUTPUT_FILE_PREFIX cannot be used with FLOWCELL_BARCODE or LANE".into(),
                    );
                }
            } else {
                opts.req("FLOWCELL_BARCODE")?;
            }
            opts.req("PAIRED_RUN")?;
            if present("RUN_BARCODE") && present("READ_NAME_PREFIX") {
                return Err("RUN_BARCODE cannot be used with READ_NAME_PREFIX".into());
            }
            let text = |key| opts.opt(key).map(str::to_owned);
            let integer = |key| opts.opt(key).map(str::parse::<i32>).transpose();
            let mut job = BamToBfq {
                flowcell_barcode: text("FLOWCELL_BARCODE"),
                output_file_prefix: text("OUTPUT_FILE_PREFIX"),
                read_name_prefix: text("READ_NAME_PREFIX"),
                run_barcode: text("RUN_BARCODE"),
                reference_sequence: text("REFERENCE_SEQUENCE"),
                lane: integer("LANE")?,
                paired_run: Some(opts.flag("PAIRED_RUN", false)),
                clip_adapters: opts.flag("CLIP_ADAPTERS", true),
                bases_to_write: integer("BASES_TO_WRITE")?,
                reads_to_align: integer("READS_TO_ALIGN")?,
                ..Default::default()
            };
            if opts.supplied.contains_key("READ_CHUNK_SIZE") {
                job.read_chunk_size = integer("READ_CHUNK_SIZE")?;
            }
            if opts.supplied.contains_key("INCLUDE_NON_PF_READS") {
                job.include_non_pf_reads = opts.opt("INCLUDE_NON_PF_READS").map(|v| v == "true");
            }
            job.customCommandLineValidation()?;
            return job.doWork(input, dir);
        }
        "GtcToVcf" => {
            let program = NativeCommandLine {
                name: tool,
                command: "",
                legacy: opts.legacy,
            };
            let job = GtcToVcf {
                input: opts.req("INPUT")?,
                output: opts.req("OUTPUT")?,
                reference: if GtcToVcf::requiresReference() {
                    opts.req("REFERENCE_SEQUENCE")?
                } else {
                    ""
                },
                manifest: opts.req("EXTENDED_ILLUMINA_MANIFEST")?,
                cluster: opts.req("CLUSTER_FILE")?,
                bpm: opts.req("ILLUMINA_BEAD_POOL_MANIFEST_FILE")?,
                sample_alias: opts.req("SAMPLE_ALIAS")?,
                expected_gender: opts.opt("EXPECTED_GENDER"),
                pipeline_version: opts.opt("PIPELINE_VERSION"),
                analysis_version_number: opts
                    .opt("ANALYSIS_VERSION_NUMBER")
                    .map(str::parse)
                    .transpose()?,
                gender_gtc: opts.opt("GENDER_GTC"),
                fingerprint_vcf: opts.opt("FINGERPRINT_GENOTYPES_VCF_FILE"),
                strict: opts.flag("DO_NOT_ALLOW_CALLS_ON_ZEROED_OUT_ASSAYS", false),
                max_records: opts.int("MAX_RECORDS_IN_RAM", 500_000)?,
                tmp_dirs: opts.all("TMP_DIR"),
                picard_version: program.getVersion(),
            };
            let dict = job.customCommandLineValidation()?;
            return job.doWork(dict);
        }
        "CreateExtendedIlluminaManifest" => {
            let job = CreateExtendedIlluminaManifest {
                input: opts.req("INPUT")?,
                output: opts.req("OUTPUT")?,
                report: opts.req("REPORT_FILE")?,
                reference: CreateExtendedIlluminaManifest::makeReferenceArgumentCollection(
                    opts.req("REFERENCE_SEQUENCE")?,
                ),
                bad: opts.opt("BAD_ASSAYS_FILE"),
                cluster: opts.opt("CLUSTER_FILE"),
                db: opts.opt("DBSNP_FILE"),
                duplicates: opts.flag("FLAG_DUPLICATES", true),
                target: opts.opt("TARGET_BUILD").unwrap_or("37"),
                builds: opts.all("SUPPORTED_BUILD"),
                references: opts.all("SUPPORTED_REFERENCE_FILE"),
                chains: opts.all("SUPPORTED_CHAIN_FILE"),
            };
            job.customCommandLineValidation()?;
            return job.doWork();
        }
        "CompareGtcFiles" => {
            let inputs = opts.all("INPUT");
            // Only the legacy parser enforces minElements and maxElements.
            // Barclay checks presence, then doWork reads positions 0 and 1.
            if opts.legacy && inputs.len() != 2 {
                return Err("Option INPUT must be specified exactly twice.".into());
            }
            opts.req("INPUT")?;
            return CompareGtcFiles::default().doWork(
                inputs,
                opts.req("ILLUMINA_BEAD_POOL_MANIFEST_FILE")?,
                opts.opt("VERBOSITY").unwrap_or("INFO"),
            );
        }
        "BpmToNormalizationManifestCsv" => {
            return BpmToNormalizationManifestCsv::doWork(
                opts.req("INPUT")?,
                opts.req("CLUSTER_FILE")?,
                opts.req("OUTPUT")?,
            );
        }
        "MergePedIntoVcf" => {
            return MergePedIntoVcf::doWork(
                opts.req("ORIGINAL_VCF")?,
                opts.req("PED_FILE")?,
                opts.req("MAP_FILE")?,
                opts.req("ZCALL_THRESHOLDS_FILE")?,
                opts.req("ZCALL_VERSION")?,
                opts.req("OUTPUT")?,
            );
        }
        "VcfToAdpc" => {
            return VcfToAdpc::doWork(
                opts.all("VCF"),
                opts.req("OUTPUT")?,
                opts.req("SAMPLES_FILE")?,
                opts.req("NUM_MARKERS_FILE")?,
            );
        }
        "CollectArraysVariantCallingMetrics" => {
            let mut job = CollectArraysVariantCallingMetrics {
                input: opts.req("INPUT")?,
                output: opts.req("OUTPUT")?,
                dbsnp: opts.req("DBSNP")?,
                sequence_dictionary: opts.opt("SEQUENCE_DICTIONARY"),
                num_processors: opts.int("NUM_PROCESSORS", 0)?,
                call_rate_pf_threshold: parse_native_double(
                    opts.opt("CALL_RATE_PF_THRESHOLD").unwrap_or("0.98"),
                )?,
                headers: state.getMetricsFile(),
            };
            if let Some(errors) = job.customCommandLineValidation() {
                return Err(errors.join("\n").into());
            }
            return job.doWork();
        }
        "CollectVariantCallingMetrics" => {
            return CollectVariantCallingMetrics {
                input: opts.req("INPUT")?,
                output: opts.req("OUTPUT")?,
                dbsnp: opts.req("DBSNP")?,
                target_intervals: opts.opt("TARGET_INTERVALS"),
                sequence_dictionary: opts.opt("SEQUENCE_DICTIONARY"),
                gvcf_input: opts.flag("GVCF_INPUT", false),
                thread_count: opts.int("THREAD_COUNT", 1)?,
                headers: state.getMetricsFile(),
            }
            .doWork();
        }
        "AccumulateVariantCallingMetrics" => {
            return AccumulateVariantCallingMetrics {
                input: opts.all("INPUT"),
                output: opts.req("OUTPUT")?,
                headers: state.getMetricsFile(),
            }
            .doWork();
        }
        "LiftoverVcf" => {
            return LiftoverVcf {
                input: opts.req("INPUT")?,
                output: opts.req("OUTPUT")?,
                reference: opts.req("REFERENCE_SEQUENCE")?,
                chain: opts.req("CHAIN")?,
                reject: opts.req("REJECT")?,
                warn_on_missing_contig: opts.flag("WARN_ON_MISSING_CONTIG", false),
                log_failed_intervals: opts.flag("LOG_FAILED_INTERVALS", true),
                write_original_position: opts.flag("WRITE_ORIGINAL_POSITION", false),
                write_original_alleles: opts.flag("WRITE_ORIGINAL_ALLELES", false),
                min_match: parse_native_double(opts.opt("LIFTOVER_MIN_MATCH").unwrap_or("1"))?,
                allow_missing_fields: opts.flag("ALLOW_MISSING_FIELDS_IN_HEADER", false),
                recover_swapped: opts.flag("RECOVER_SWAPPED_REF_ALT", false),
                tags_to_reverse: opts.all("TAGS_TO_REVERSE").to_vec(),
                tags_to_drop: opts.all("TAGS_TO_DROP").to_vec(),
                disable_sort: opts.flag("DISABLE_SORT", false),
                create_index: opts.flag("CREATE_INDEX", false),
                max_records_in_ram: opts.int("MAX_RECORDS_IN_RAM", 500_000)?,
                tmp_dirs: opts.all("TMP_DIR"),
            }
            .doWork();
        }
        "FindMendelianViolations" => {
            return FindMendelianViolations {
                input: opts.req("INPUT")?.to_owned(),
                output: opts.req("OUTPUT")?.to_owned(),
                trios: opts.req("TRIOS")?.to_owned(),
                vcf_dir: opts.opt("VCF_DIR").map(str::to_owned),
                min_gq: opts.int("MIN_GQ", 30)?,
                min_dp: opts.int("MIN_DP", 0)?,
                min_het_fraction: parse_native_double(
                    opts.opt("MIN_HET_FRACTION").unwrap_or("0.3"),
                )?,
                skip: opts.all("SKIP_CHROMS").to_vec(),
                male: opts.all("MALE_CHROMS").to_vec(),
                female: opts.all("FEMALE_CHROMS").to_vec(),
                par: opts.all("PSEUDO_AUTOSOMAL_REGIONS").to_vec(),
                thread_count: opts.int("THREAD_COUNT", 1)?,
                tab_mode: opts.flag("TAB_MODE", false),
                headers: state.getMetricsFile(),
            }
            .doWork();
        }
        "GenotypeConcordance" => {
            let mut job = GenotypeConcordance {
                truth_vcf: opts.req("TRUTH_VCF")?,
                call_vcf: opts.req("CALL_VCF")?,
                truth_sample: opts.opt("TRUTH_SAMPLE"),
                call_sample: opts.opt("CALL_SAMPLE"),
                output: opts.req("OUTPUT")?,
                output_vcf: opts.flag("OUTPUT_VCF", false),
                intervals: opts.all("INTERVALS"),
                intersect_intervals: opts.flag("INTERSECT_INTERVALS", true),
                min_gq: opts.int("MIN_GQ", 0)?,
                min_dp: opts.int("MIN_DP", 0)?,
                output_all_rows: opts.flag("OUTPUT_ALL_ROWS", false),
                use_vcf_index: opts.flag("USE_VCF_INDEX", false),
                missing_sites_hom_ref: opts.flag("MISSING_SITES_HOM_REF", false),
                ignore_filter_status: opts.flag("IGNORE_FILTER_STATUS", false),
                headers: state.getMetricsFile(),
                snp_counter: Default::default(),
                indel_counter: Default::default(),
            };
            return job.doWork();
        }
        "FilterSamReads" => {
            use rupicard_core::picard::sam::filter_sam_reads::{Filter, FilterSamReads};
            let required = |key: &str| {
                opts.opt(key).ok_or_else(|| {
                    if opts.legacy {
                        format!("ERROR: Option '{key}' is required.")
                    } else {
                        format!("Argument {key} was missing: Argument '{key}' is required")
                    }
                })
            };
            let input = required("INPUT")?;
            let filter = Filter::new(required("FILTER")?)?;
            let output = required("OUTPUT")?;
            let io = AlignmentIo {
                reference: opts.opt("REFERENCE_SEQUENCE").map(Into::into),
                policy: policy.to_owned(),
                index: opts.flag("CREATE_INDEX", false),
                md5: opts.flag("CREATE_MD5_FILE", false),
                compression: opts.int("COMPRESSION_LEVEL", 5)?,
                max_records: Some(opts.int("MAX_RECORDS_IN_RAM", 500000)?),
                tmp: opts.all("TMP_DIR").last().map(Into::into),
            };
            let job = FilterSamReads {
                input,
                output,
                filter,
                io,
                read_list: opts.opt("READ_LIST_FILE"),
                intervals: opts.opt("INTERVAL_LIST"),
                javascript: opts.opt("JAVASCRIPT_FILE"),
                tag: opts.opt("TAG"),
                tag_values: opts.all("TAG_VALUE"),
                sort_order: opts
                    .opt("SORT_ORDER")
                    .map(|v| {
                        FastqToSam::parse_order(v).map_err(|_| {
                            format!("ERROR: '{v}' is not a valid value for SortOrder.")
                        })
                    })
                    .transpose()?,
                write_reads_files: opts.flag("WRITE_READS_FILES", false),
            };
            if let Some(err) = job.customCommandLineValidation() {
                return Err(err.join("\n").into());
            }
            return Ok(job.doWork());
        }
        "FilterVcf" => {
            use rupicard_core::picard::vcf::filter::filter_vcf::FilterVcf;
            let mut job = FilterVcf::new();
            job.create_index = opts.flag("CREATE_INDEX", job.create_index);
            job.min_gq = opts.int("MIN_GQ", job.min_gq)?;
            job.min_dp = opts.int("MIN_DP", job.min_dp)?;
            job.min_ab = opts
                .opt("MIN_AB")
                .map(parse_native_double)
                .transpose()?
                .unwrap_or(job.min_ab);
            job.min_qd = opts
                .opt("MIN_QD")
                .map(parse_native_double)
                .transpose()?
                .unwrap_or(job.min_qd);
            job.max_fs = opts
                .opt("MAX_FS")
                .map(parse_native_double)
                .transpose()?
                .unwrap_or(job.max_fs);
            return job.doWork(
                opts.req("INPUT")?,
                opts.req("OUTPUT")?,
                opts.opt("JAVASCRIPT_FILE"),
            );
        }
        "CollectIndependentReplicateMetrics" => {
            use rupicard_core::picard::analysis::replicates::collect_independent_replicate_metrics::CollectIndependentReplicateMetrics;
            for key in ["INPUT", "OUTPUT", "VCF"] {
                if opts.opt(key).is_none() {
                    return Err(format!("ERROR: Option '{key}' is required.").into());
                }
            }
            let mut job = CollectIndependentReplicateMetrics {
                input: opts.req("INPUT")?,
                vcf: opts.req("VCF")?,
                output: opts.req("OUTPUT")?,
                matrix: opts.opt("MATRIX_OUTPUT"),
                sample: opts.opt("SAMPLE").map(str::to_owned),
                mq: opts.int("MINIMUM_MQ", 40)?,
                gq: opts.int("MINIMUM_GQ", 90)?,
                bq: opts.int("MINIMUM_BQ", 17)?,
                barcode_bq: opts.int("MINIMUM_BARCODE_BQ", 30)?,
                paired: opts.flag("FILTER_UNPAIRED_READS", true),
                step: opts.int("PROGRESS_STEP_INTERVAL", 100000)?,
                stop: opts.int("STOP_AFTER", 0)?,
                tag: opts.opt("BARCODE_TAG").unwrap_or("RX"),
                quality: opts.opt("BARCODE_BQ").unwrap_or("QX"),
                io: AlignmentIo {
                    policy: policy.into(),
                    reference: opts.opt("REFERENCE_SEQUENCE").map(Into::into),
                    max_records: Some(opts.int("MAX_RECORDS_IN_RAM", 500000)?),
                    tmp: opts.all("TMP_DIR").last().map(Into::into),
                    ..Default::default()
                },
                headers: state.getMetricsFile(),
            };
            return job.doWork();
        }
        "ValidateSamFile" => {
            use rupicard_core::picard::sam::validate_sam_file::{ReturnTypes, ValidateSamFile};
            let Some(input) = opts.opt("INPUT") else {
                eprintln!(
                    r#"Cannot invoke "picard.nio.PicardHtsPath.toPath()" because "this.INPUT" is null"#
                );
                return Ok(ReturnTypes::FAILED.value());
            };
            let mode = opts
                .opt("MODE")
                .or_else(|| (!opts.supplied.contains_key("MODE")).then_some("VERBOSE"));
            let index = opts.opt("INDEX_VALIDATION_STRINGENCY").unwrap_or_else(|| {
                if opts.supplied.contains_key("INDEX_VALIDATION_STRINGENCY") {
                    "null"
                } else {
                    "EXHAUSTIVE"
                }
            });
            let mut job = ValidateSamFile {
                input: validation_path(input)?,
                output: opts.opt("OUTPUT").map(validation_path).transpose()?,
                reference: opts.opt("REFERENCE_SEQUENCE").map(local_path).transpose()?,
                summary: mode == Some("SUMMARY"),
                ignore: ValidateSamFile::ignored(opts.all("IGNORE"))?,
                max_output: if opts.supplied.contains_key("MAX_OUTPUT")
                    && opts.opt("MAX_OUTPUT").is_none()
                {
                    None
                } else {
                    Some(opts.int("MAX_OUTPUT", 100)?)
                },
                ignore_warnings: opts.flag("IGNORE_WARNINGS", false),
                validate_index: opts.flag("VALIDATE_INDEX", true),
                index_validation_stringency: index.to_owned(),
                bisulfite: opts.flag("IS_BISULFITE_SEQUENCED", false),
                max_temp_files: opts.int("MAX_OPEN_TEMP_FILES", 8000)?,
                skip_mate: opts.flag("SKIP_MATE_VALIDATION", false),
            };
            if let Some(messages) = job.customCommandLineValidation() {
                return Err(messages.join("\n").into());
            }
            return Ok(job.do_work_with_mode(mode.map(|m| m == "SUMMARY")));
        }
        "CollectRnaSeqMetrics" => {
            for key in ["REF_FLAT", "STRAND_SPECIFICITY", "INPUT", "OUTPUT"] {
                if opts.opt(key).is_none() {
                    if opts.legacy {
                        return Err(format!("ERROR: Option '{key}' is required.").into());
                    }
                    return Err(format!(
                        "Argument {key} was missing: Argument '{key}' is required"
                    )
                    .into());
                }
            }
            let strand = opts.req("STRAND_SPECIFICITY")?;
            let strand = StrandSpecificity::valueOf(strand).map_err(|_| {
                format!("ERROR: '{strand}' is not a valid value for StrandSpecificity.")
            })?;
            let mut scan = SinglePassSamProgram {
                input: opts.req("INPUT")?,
                io: AlignmentIo {
                    policy: policy.into(),
                    ..Default::default()
                },
                assume_sorted: opts.flag("ASSUME_SORTED", true),
                stop_after: opts.opt("STOP_AFTER").unwrap_or("0").parse()?,
            };
            scan.setReferenceSequence(opts.opt("REFERENCE_SEQUENCE"));
            let mut args = SinglePassSamProgram::getOutputArgumentCollection();
            args.output = opts.opt("OUTPUT");
            let command = opts.command_line(&schema, tool, opts.legacy)?;
            let mut job = CollectRnaSeqMetrics {
                INPUT: opts.req("INPUT")?,
                OUTPUT: args.getOutputFile().ok_or("Missing required OUTPUT")?,
                REF_FLAT: opts.req("REF_FLAT")?,
                RIBOSOMAL_INTERVALS: opts.opt("RIBOSOMAL_INTERVALS"),
                STRAND_SPECIFICITY: strand,
                MINIMUM_LENGTH: opts.int("MINIMUM_LENGTH", 500)?,
                CHART_OUTPUT: opts.opt("CHART_OUTPUT"),
                IGNORE_SEQUENCE: opts.all("IGNORE_SEQUENCE"),
                RRNA_FRAGMENT_PERCENTAGE: parse_native_double(
                    opts.opt("RRNA_FRAGMENT_PERCENTAGE").unwrap_or("0.8"),
                )?,
                METRIC_ACCUMULATION_LEVEL: opts
                    .all("METRIC_ACCUMULATION_LEVEL")
                    .iter()
                    .map(|v| MetricAccumulationLevel::valueOf(v))
                    .collect::<Result<Vec<_>, _>>()?,
                END_BIAS_BASES: opts.int("END_BIAS_BASES", 100)?,
                collector: None,
                plotSubtitle: String::new(),
                file: metrics_file(&command, started)?,
            };
            if let Some(errors) = job.customCommandLineValidation()? {
                return Err(errors.join("\n").into());
            }
            scan.doWork(&mut job)?;
        }
        "CheckFingerprint" => {
            use rupicard_core::picard::fingerprint::check_fingerprint::CheckFingerprint;
            let output = opts.opt("OUTPUT");
            let summary = opts.opt("SUMMARY_OUTPUT");
            let detail = opts.opt("DETAIL_OUTPUT");
            let missing = |argument: &str, mutex: Option<&str>| match (opts.legacy, mutex) {
                (true, None) => format!("Option '{argument}' is required."),
                (false, None) => {
                    format!("Argument {argument} was missing: Argument '{argument}' is required")
                }
                (true, Some(excluding)) => format!(
                    "Option '{argument}' is required unless any of [{excluding}] are specified."
                ),
                (false, Some(excluding)) => format!(
                    "Argument {argument} was missing: Argument '{argument}' is required unless one of {{[{excluding}]}} are provided"
                ),
            };
            let input = opts.opt("INPUT").ok_or_else(|| missing("INPUT", None))?;
            match (output, summary, detail) {
                (None, None, None) => {
                    return Err(missing("OUTPUT", Some("SUMMARY_OUTPUT, DETAIL_OUTPUT")).into());
                }
                (None, None, Some(_)) => {
                    return Err(missing("SUMMARY_OUTPUT", Some("OUTPUT")).into());
                }
                (None, Some(_), None) => {
                    return Err(missing("DETAIL_OUTPUT", Some("OUTPUT")).into());
                }
                (Some(_), None, None) | (None, Some(_), Some(_)) => {}
                _ => {
                    let conflicts = match (summary, detail) {
                        (Some(_), Some(_)) => "SUMMARY_OUTPUT DETAIL_OUTPUT",
                        (Some(_), None) => "SUMMARY_OUTPUT",
                        _ => "DETAIL_OUTPUT",
                    };
                    let text = if opts.legacy {
                        format!(
                            "Option 'OUTPUT' cannot be used in conjunction with option(s) {conflicts}"
                        )
                    } else {
                        format!(
                            "Argument 'OUTPUT' cannot be used in conjunction with argument(s) {conflicts}"
                        )
                    };
                    return Err(text.into());
                }
            }
            let genotypes = opts
                .opt("GENOTYPES")
                .ok_or_else(|| missing("GENOTYPES", None))?;
            let haplotype_map = opts
                .opt("HAPLOTYPE_MAP")
                .ok_or_else(|| missing("HAPLOTYPE_MAP", None))?;
            let mut check = CheckFingerprint {
                input,
                genotypes,
                haplotype_map,
                output,
                summary_output: summary,
                detail_output: detail,
                reference_sequence: opts.opt("REFERENCE_SEQUENCE"),
                observed_sample_alias: opts.opt("OBSERVED_SAMPLE_ALIAS"),
                expected_sample_alias: opts.opt("EXPECTED_SAMPLE_ALIAS").map(str::to_owned),
                genotype_lod_threshold: parse_native_double(
                    opts.opt("GENOTYPE_LOD_THRESHOLD").unwrap_or("5.0"),
                )?,
                ignore_read_groups: opts.flag("IGNORE_READ_GROUPS", false),
                exit_code_when_expected_sample_not_found: opts
                    .int("EXIT_CODE_WHEN_EXPECTED_SAMPLE_NOT_FOUND", 1)?,
                exit_code_when_no_valid_checks: opts.int("EXIT_CODE_WHEN_NO_VALID_CHECKS", 2)?,
                headers: state.getMetricsFile(),
            };
            if let Some(errors) = check.customCommandLineValidation() {
                return Err(errors.join("\n").into());
            }
            return check.doWork();
        }
        "IdentifyContaminant" | "ExtractFingerprint" => {
            use rupicard_core::picard::fingerprint::{
                extract_fingerprint::ExtractFingerprint, identify_contaminant::IdentifyContaminant,
            };
            let req = |name: &str| {
                opts.opt(name).ok_or_else(|| {
                    if opts.legacy {
                        format!("Option '{name}' is required.")
                    } else {
                        format!("Argument {name} was missing: Argument '{name}' is required")
                    }
                })
            };
            let input = req("INPUT")?;
            let output = req("OUTPUT")?;
            let haplotype_map = req("HAPLOTYPE_MAP")?;
            let contamination = parse_native_double(opts.opt("CONTAMINATION").unwrap_or("0.0"))?;
            let sample_alias = opts.opt("SAMPLE_ALIAS");
            let verbosity = opts.opt("VERBOSITY").unwrap_or("INFO");
            let test_input_readability = opts.flag("TEST_INPUT_READABILITY", true);
            let reference_sequence = req("REFERENCE_SEQUENCE")?;
            if tool == "IdentifyContaminant" {
                let identify = IdentifyContaminant {
                    input,
                    output,
                    haplotype_map,
                    contamination,
                    sample_alias,
                    verbosity,
                    test_input_readability,
                    reference_sequence,
                    validation_stringency: policy,
                    locus_max_reads: opts.int("LOCUS_MAX_READS", 200)?,
                    extract_contaminated: opts.flag("EXTRACT_CONTAMINATED", false),
                };
                return identify.doWork();
            }
            let mut extract = ExtractFingerprint {
                input,
                output,
                haplotype_map,
                contamination,
                sample_alias,
                verbosity,
                test_input_readability,
                reference_sequence,
                validation_stringency: policy,
                locus_max_reads: opts.int("LOCUS_MAX_READS", 50)?,
                extract_contamination: opts.flag("EXTRACT_CONTAMINATION", false),
                reader_reference: Some(reference_sequence),
                extract_non_representatives_too: opts
                    .flag("EXTRACT_NON_REPRESENTATIVES_TOO", false),
            };
            return extract.doWork();
        }
        "CalculateFingerprintMetrics" => {
            use rupicard_core::picard::fingerprint::{
                calculate_fingerprint_metrics::CalculateFingerprintMetrics,
                crosscheck_metric::DataType,
            };
            let required = |key: &str| {
                opts.opt(key).ok_or_else(|| {
                    if opts.legacy {
                        format!("Option '{key}' is required.")
                    } else {
                        format!("Argument {key} was missing: Argument '{key}' is required")
                    }
                })
            };
            let input = opts.all("INPUT");
            if input.is_empty() && !opts.legacy {
                return Err("Argument INPUT was missing: Argument 'INPUT' is required".into());
            }
            let calculate_by = if opts.supplied.contains_key("CALCULATE_BY")
                && opts.opt("CALCULATE_BY").is_none()
            {
                None
            } else {
                let name = opts.opt("CALCULATE_BY").unwrap_or("READGROUP");
                Some(DataType::values().into_iter().find(|x|x.name()==name).ok_or_else(||{
                    if opts.legacy { format!("'{name}' is not a valid value for DataType.") }
                    else {format!("Argument CALCULATE_BY has a bad value: {name}. '{name}' is not a valid value for DataType. Allowed values are Possible values: {{FILE, SAMPLE, LIBRARY, READGROUP}} ")}
                })?)
            };
            let tool = CalculateFingerprintMetrics {
                input,
                output: required("OUTPUT")?,
                haplotype_map: required("HAPLOTYPE_MAP")?,
                calculate_by,
                test_input_readability: opts.flag("TEST_INPUT_READABILITY", true),
                headers: state.getMetricsFile(),
            };
            return tool.doWork();
        }
        "CrosscheckFingerprints" | "CrosscheckReadGroupFingerprints" => {
            use rupicard_core::picard::fingerprint::{
                crosscheck_fingerprints::{CrosscheckFingerprints, ValidationStringency},
                crosscheck_metric::DataType,
                crosscheck_read_group_fingerprints::CrosscheckReadGroupFingerprints,
                fingerprint::CrosscheckMode,
            };
            let value = |key: &str| opts.opt(key).map(str::to_owned);
            let empty = |key: &str| opts.supplied.contains_key(key) && opts.opt(key).is_none();
            let number =
                |key: &str, default: &str| parse_native_double(opts.opt(key).unwrap_or(default));
            let input = opts.all("INPUT");
            if input.is_empty() && !opts.legacy {
                return Err("Argument INPUT was missing: Argument 'INPUT' is required".into());
            }
            let haplotype_map = value("HAPLOTYPE_MAP").ok_or({
                if opts.legacy {
                    "Option 'HAPLOTYPE_MAP' is required."
                } else {
                    "Argument HAPLOTYPE_MAP was missing: Argument 'HAPLOTYPE_MAP' is required"
                }
            })?;
            for (a, b) in [
                ("INPUT_SAMPLE_MAP", "INPUT_SAMPLE_FILE_MAP"),
                ("SECOND_INPUT", "MATRIX_OUTPUT"),
                (
                    "EXPECT_ALL_READ_GROUPS_TO_MATCH",
                    "EXPECT_ALL_GROUPS_TO_MATCH",
                ),
            ] {
                if opts.opt(a).is_some() && opts.opt(b).is_some() {
                    if opts.legacy {
                        return Err(format!(
                            "Option '{a}' cannot be used in conjunction with option(s) {b}"
                        )
                        .into());
                    }
                    return Err(format!(
                        "Argument '{a}' cannot be used in conjunction with argument(s) {b}"
                    )
                    .into());
                }
            }
            let kind = if empty("CROSSCHECK_BY") {
                None
            } else {
                let raw = opts.opt("CROSSCHECK_BY").unwrap_or("READGROUP");
                Some(DataType::values().into_iter().find(|t|t.name()==raw).ok_or_else(||if opts.legacy{format!("'{raw}' is not a valid value for DataType.")}else{format!("Argument CROSSCHECK_BY has a bad value: {raw}. '{raw}' is not a valid value for DataType. Allowed values are Possible values: {{FILE, SAMPLE, LIBRARY, READGROUP}} ")})?)
            };
            let mode = if empty("CROSSCHECK_MODE") {
                None
            } else {
                Some(
                    match opts.opt("CROSSCHECK_MODE").unwrap_or("CHECK_SAME_SAMPLE") {
                        "CHECK_SAME_SAMPLE" => CrosscheckMode::CheckSameSample,
                        "CHECK_ALL_OTHERS" => CrosscheckMode::CheckAllOthers,
                        bad => {
                            let message =
                                format!("'{bad}' is not a valid value for CrosscheckMode.");
                            if opts.legacy {
                                return Err(message.into());
                            }
                            let first = CrosscheckMode::CheckSameSample.getHelpDoc();
                            let other = CrosscheckMode::CheckAllOthers.getHelpDoc();
                            return Err(format!("Argument CROSSCHECK_MODE has a bad value: {bad}. {message} Allowed values are CHECK_SAME_SAMPLE ({first})\nCHECK_ALL_OTHERS ({other})").into());
                        }
                    },
                )
            };
            let mut base = CrosscheckFingerprints::default();
            base.INPUT = Some(input.to_vec());
            base.INPUT_INDEX_MAP = value("INPUT_INDEX_MAP");
            base.REQUIRE_INDEX_FILES = opts.flag("REQUIRE_INDEX_FILES", false);
            base.INPUT_SAMPLE_MAP = value("INPUT_SAMPLE_MAP");
            base.INPUT_SAMPLE_FILE_MAP = value("INPUT_SAMPLE_FILE_MAP");
            base.SECOND_INPUT = Some(opts.all("SECOND_INPUT").to_vec());
            base.SECOND_INPUT_INDEX_MAP = value("SECOND_INPUT_INDEX_MAP");
            base.SECOND_INPUT_SAMPLE_MAP = value("SECOND_INPUT_SAMPLE_MAP");
            base.SAMPLE_INDIVIDUAL_MAP = value("SAMPLE_INDIVIDUAL_MAP");
            base.CROSSCHECK_MODE = mode;
            base.OUTPUT = value("OUTPUT");
            base.MATRIX_OUTPUT = value("MATRIX_OUTPUT");
            base.HAPLOTYPE_MAP = haplotype_map;
            base.LOD_THRESHOLD = number("LOD_THRESHOLD", "0.0")?;
            base.CROSSCHECK_BY = kind;
            base.NUM_THREADS = opts.int("NUM_THREADS", 1)?;
            base.CALCULATE_TUMOR_AWARE_RESULTS = opts.flag("CALCULATE_TUMOR_AWARE_RESULTS", true);
            base.ALLOW_DUPLICATE_READS = opts.flag("ALLOW_DUPLICATE_READS", false);
            base.GENOTYPING_ERROR_RATE = number("GENOTYPING_ERROR_RATE", "0.01")?;
            base.OUTPUT_ERRORS_ONLY = opts.flag("OUTPUT_ERRORS_ONLY", false);
            base.LOSS_OF_HET_RATE = number("LOSS_OF_HET_RATE", "0.5")?;
            base.EXPECT_ALL_GROUPS_TO_MATCH = opts.flag("EXPECT_ALL_GROUPS_TO_MATCH", false);
            base.EXIT_CODE_WHEN_MISMATCH = opts.int("EXIT_CODE_WHEN_MISMATCH", 1)?;
            base.EXIT_CODE_WHEN_NO_VALID_CHECKS = opts.int("EXIT_CODE_WHEN_NO_VALID_CHECKS", 1)?;
            base.MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK =
                number("MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK", "3.0")?;
            base.TEST_INPUT_READABILITY = opts.flag("TEST_INPUT_READABILITY", true);
            base.REFERENCE_SEQUENCE = value("REFERENCE_SEQUENCE").map(std::path::PathBuf::from);
            base.VALIDATION_STRINGENCY = ValidationStringency::valueOf(policy)?;
            base.headers = state.getMetricsFile();
            if tool == "CrosscheckReadGroupFingerprints" {
                let mut sub = CrosscheckReadGroupFingerprints {
                    base,
                    CROSSCHECK_SAMPLES: opts.flag("CROSSCHECK_SAMPLES", false),
                    CROSSCHECK_LIBRARIES: opts.flag("CROSSCHECK_LIBRARIES", false),
                    EXPECT_ALL_READ_GROUPS_TO_MATCH: opts
                        .flag("EXPECT_ALL_READ_GROUPS_TO_MATCH", false),
                };
                if let Some(errors) = sub.customCommandLineValidation()? {
                    return Err(errors.join("\n").into());
                }
                return sub.doWork();
            }
            if let Some(errors) = base.customCommandLineValidation()? {
                return Err(errors.join("\n").into());
            }
            return base.doWork();
        }
        "FixVcfHeader" => {
            return FixVcfHeader::doWork(
                opts.req("INPUT")?,
                opts.req("OUTPUT")?,
                opts.opt("HEADER"),
                opts.int("CHECK_FIRST_N_RECORDS", -1)?,
                opts.flag("ENFORCE_SAME_SAMPLES", true),
            );
        }
        "GatherVcfs" => {
            let mut job = GatherVcfs::new();
            job.create_index = opts.flag("CREATE_INDEX", job.create_index);
            return job.doWork(
                opts.all("INPUT"),
                opts.req("OUTPUT")?,
                opts.all("COMMENT"),
                opts.flag("REORDER_INPUT_BY_FIRST_VARIANT", false),
            );
        }
        "MergeVcfs" => {
            let mut job = MergeVcfs::new();
            job.create_index = opts.flag("CREATE_INDEX", job.create_index);
            job.reference_sequence = opts.opt("REFERENCE_SEQUENCE").map(str::to_owned);
            return job.doWork(
                opts.all("INPUT"),
                opts.req("OUTPUT")?,
                opts.opt("SEQUENCE_DICTIONARY"),
                opts.all("COMMENT"),
            );
        }
        "SortVcf" => {
            let mut job = SortVcf::new();
            job.create_index = opts.flag("CREATE_INDEX", job.create_index);
            job.reference_sequence = opts.opt("REFERENCE_SEQUENCE").map(str::to_owned);
            return job.run_with_options(
                opts.all("INPUT"),
                opts.req("OUTPUT")?,
                opts.opt("SEQUENCE_DICTIONARY"),
                if opts.supplied.contains_key("MAX_RECORDS_IN_RAM") {
                    opts.opt("MAX_RECORDS_IN_RAM").map(str::parse).transpose()?
                } else {
                    Some(500_000)
                },
                opts.all("TMP_DIR"),
            );
        }
        "VcfFormatConverter" => {
            let mut job = VcfFormatConverter::new();
            job.create_index = opts.flag("CREATE_INDEX", job.create_index);
            return job.doWork(
                opts.req("INPUT")?,
                opts.req("OUTPUT")?,
                opts.flag("REQUIRE_INDEX", true),
            );
        }
        "UpdateVcfSequenceDictionary" => {
            return UpdateVcfSequenceDictionary::doWork(
                opts.req("INPUT")?,
                opts.req("OUTPUT")?,
                opts.req("SEQUENCE_DICTIONARY")?,
                opts.flag("CREATE_INDEX", false),
            );
        }
        "RenameSampleInVcf" => {
            return RenameSampleInVcf::doWork(
                opts.req("INPUT")?,
                opts.req("OUTPUT")?,
                opts.opt("OLD_SAMPLE_NAME"),
                opts.req("NEW_SAMPLE_NAME")?,
                opts.flag("CREATE_INDEX", false),
            );
        }
        "SplitVcfs" => {
            let mut job = SplitVcfs::new();
            job.create_index = opts.flag("CREATE_INDEX", job.create_index);
            job.reference_sequence = opts.opt("REFERENCE_SEQUENCE").map(str::to_owned);
            return job.doWork(
                opts.req("INPUT")?,
                opts.req("SNP_OUTPUT")?,
                opts.req("INDEL_OUTPUT")?,
                opts.opt("SEQUENCE_DICTIONARY"),
                opts.flag("STRICT", true),
            );
        }
        "MakeSitesOnlyVcf" => {
            let mut job = MakeSitesOnlyVcf::new();
            job.create_index = opts.flag("CREATE_INDEX", job.create_index);
            return job.doWork(
                opts.req("INPUT")?,
                opts.req("OUTPUT")?,
                opts.all("SAMPLE").iter().map(String::as_str).collect(),
            );
        }
        "MakeVcfSampleNameMap" => {
            return MakeVcfSampleNameMap::doWork(
                opts.all("INPUT").iter().map(String::as_str).collect(),
                opts.req("OUTPUT")?,
            );
        }
        "VcfToIntervalList" => {
            return VcfToIntervalList::doWork(
                opts.req("INPUT")?,
                opts.req("OUTPUT")?,
                opts.flag("INCLUDE_FILTERED", false),
                opts.opt("VARIANT_ID_METHOD").unwrap_or("CONCAT_ALL"),
            );
        }
        "BedToIntervalList" => BedToIntervalList::doWork(
            opts.req("INPUT")?,
            opts.req("OUTPUT")?,
            opts.req("SEQUENCE_DICTIONARY")?,
            opts.flag("SORT", true),
            opts.flag("UNIQUE", false),
            opts.flag("DROP_MISSING_CONTIGS", false),
            opts.flag("KEEP_LENGTH_ZERO_INTERVALS", false),
        )?,
        "IntervalListToBed" => IntervalListToBed::doWork(
            opts.req("INPUT")?,
            opts.req("OUTPUT")?,
            opts.flag("SORT", true),
            opts.int("SCORE", 500)?,
            &opts
                .values
                .get("TMP_DIR")
                .into_iter()
                .flatten()
                .map(std::path::PathBuf::from)
                .collect::<Vec<_>>(),
        )?,
        "CreateSequenceDictionary" => {
            let mut job = CreateSequenceDictionary::new();
            job.input = opts.req("REFERENCE")?.to_owned();
            job.output = opts.opt("OUTPUT").map(str::to_owned);
            job.uri = opts.opt("URI").map(str::to_owned);
            job.assembly = opts.opt("GENOME_ASSEMBLY").map(str::to_owned);
            job.species = opts.opt("SPECIES").map(str::to_owned);
            job.alt_names = opts.opt("ALT_NAMES").map(str::to_owned);
            job.limit = opts.int("NUM_SEQUENCES", i32::MAX)?;
            job.truncate = opts.flag("TRUNCATE_NAMES_AT_WHITESPACE", true);
            job.md5 = opts.flag("CREATE_MD5_FILE", false);
            job.doWork()?;
        }
        "CalculateReadGroupChecksum" => CalculateReadGroupChecksum::doWork(
            opts.req("INPUT")?,
            opts.opt("OUTPUT"),
            opts.opt("REFERENCE_SEQUENCE"),
        )?,
        "AddCommentsToBam" => AddCommentsToBam::doWork(
            opts.req("INPUT")?,
            opts.req("OUTPUT")?,
            opts.values.get("COMMENT").ok_or("Missing COMMENT")?,
            opts.opt("REFERENCE_SEQUENCE"),
            policy,
            opts.flag("CREATE_MD5_FILE", false),
            opts.flag("CREATE_INDEX", false),
        )?,
        "MergeBamAlignment" => return merge_bam_alignment(&opts, policy),
        "DownsampleSam"
        | TILE_SAMPLE
        | TO_FASTQ
        | TO_TAGS
        | "MergeSamFiles"
        | "FixMateInformation"
        | "RevertOriginalBaseQualitiesAndAddMateCigar"
        | "ReorderSam"
        | "GatherBamFiles"
        | "ReplaceSamHeader"
        | "SplitSamByLibrary"
        | "SplitSamByNumberOfReads"
        | "AddOATag"
        | "SetNmMdAndUqTags"
        | "SetNmAndUqTags"
        | "ViewSam"
        | "AddOrReplaceReadGroups"
        | "CleanSam"
        | "FastqToSam"
        | "SortSam"
        | "SamFormatConverter" => {
            let input = opts.req(if tool == "FastqToSam" {
                "FASTQ"
            } else {
                "INPUT"
            })?;

            let tmp_dirs = opts.values.get("TMP_DIR").into_iter().flatten();
            for dir in tmp_dirs.clone() {
                let _ = std::fs::create_dir_all(dir);
            }
            let reference = match opts.opt("REFERENCE_SEQUENCE") {
                Some(raw)
                    if matches!(tool, "SortSam" | "FixMateInformation") && !raw.contains("://") =>
                {
                    Some(std::env::current_dir()?.join(native_file_name(raw)))
                }
                path => path.map(Into::into),
            };
            let io = AlignmentIo {
                reference,
                policy: policy.to_owned(),
                index: opts.flag("CREATE_INDEX", false),
                md5: opts.flag("CREATE_MD5_FILE", false),
                compression: opts.int("COMPRESSION_LEVEL", 5)?,
                max_records: Some(opts.int("MAX_RECORDS_IN_RAM", 500000)?),
                tmp: tmp_dirs.last().map(Into::into),
            };
            if tool == "FastqToSam" {
                return FastqToSam {
                    fastq: input,
                    mate: opts.opt("FASTQ2"),
                    output: opts.req("OUTPUT")?,
                    sequential: opts.flag("USE_SEQUENTIAL_FASTQS", false),
                    quality: opts
                        .opt("QUALITY_FORMAT")
                        .map(FastqToSam::parse_quality)
                        .transpose()?,
                    rg: opts.opt("READ_GROUP_NAME").unwrap_or("A"),
                    sample: opts.req("SAMPLE_NAME")?,
                    library: opts.opt("LIBRARY_NAME"),
                    platform: opts.opt("PLATFORM"),
                    unit: opts.opt("PLATFORM_UNIT"),
                    center: opts.opt("SEQUENCING_CENTER"),
                    insert: opts
                        .opt("PREDICTED_INSERT_SIZE")
                        .map(str::parse)
                        .transpose()?,
                    description: opts.opt("DESCRIPTION"),
                    date: opts
                        .opt("RUN_DATE")
                        .map(FastqToSam::parse_date)
                        .transpose()?,
                    model: opts.opt("PLATFORM_MODEL"),
                    program: opts.opt("PROGRAM_GROUP"),
                    comments: opts.all("COMMENT"),
                    order: FastqToSam::parse_order(opts.opt("SORT_ORDER").unwrap_or("queryname"))?,
                    min: opts.int("MIN_Q", 0)?,
                    max: opts.int("MAX_Q", 93)?,
                    skip: opts.flag("ALLOW_AND_IGNORE_EMPTY_LINES", false),
                    allow_empty: opts.flag("ALLOW_EMPTY_FASTQ", false),
                }
                .doWork(&io);
            }
            if tool == TILE_SAMPLE {
                let line = opts.command_line(&schema, tool, opts.legacy)?;
                let mut command = PositionBasedDownsampleSam::new(
                    parse_native_double(opts.req("FRACTION")?)?,
                    NativeCommandLine {
                        name: tool,
                        command: &line,
                        legacy: opts.legacy,
                    },
                );
                command.verbosity = opts.opt("VERBOSITY").unwrap_or("INFO");
                command.REMOVE_DUPLICATE_INFORMATION =
                    opts.flag("REMOVE_DUPLICATE_INFORMATION", true);
                command.ALLOW_MULTIPLE_DOWNSAMPLING_DESPITE_WARNINGS =
                    opts.flag("ALLOW_MULTIPLE_DOWNSAMPLING_DESPITE_WARNINGS", false);
                command.STOP_AFTER = opts.opt("STOP_AFTER").map(str::parse).transpose()?;
                if opts.supplied.contains_key("READ_NAME_REGEX") {
                    command.READ_NAME_REGEX = opts.opt("READ_NAME_REGEX");
                }
                let mut io = io;
                if opts.supplied.contains_key("MAX_RECORDS_IN_RAM")
                    && opts.opt("MAX_RECORDS_IN_RAM").is_none()
                {
                    io.max_records = None;
                }
                return command.doWork(input, opts.req("OUTPUT")?, &io);
            }
            if to_fastq(tool) {
                let boxed = |k: &str| {
                    if opts.supplied.contains_key(k) {
                        opts.opt(k).map(|x| x.eq_ignore_ascii_case("true"))
                    } else {
                        Some(false)
                    }
                };
                let command = SamToFastq {
                    FASTQ: opts.opt("FASTQ"),
                    SECOND_END_FASTQ: opts.opt("SECOND_END_FASTQ"),
                    UNPAIRED_FASTQ: opts.opt("UNPAIRED_FASTQ"),
                    OUTPUT_PER_RG: opts.flag("OUTPUT_PER_RG", false),
                    COMPRESS_OUTPUTS_PER_RG: boxed("COMPRESS_OUTPUTS_PER_RG"),
                    RG_TAG: if opts.supplied.contains_key("RG_TAG") {
                        opts.opt("RG_TAG")
                    } else {
                        Some("PU")
                    },
                    OUTPUT_DIR: opts.opt("OUTPUT_DIR"),
                    RE_REVERSE: opts.flag("RE_REVERSE", true),
                    INTERLEAVE: opts.flag("INTERLEAVE", false),
                    INCLUDE_NON_PF_READS: opts.flag("INCLUDE_NON_PF_READS", false),
                    CLIPPING_ATTRIBUTE: opts.opt("CLIPPING_ATTRIBUTE"),
                    CLIPPING_ACTION: opts.opt("CLIPPING_ACTION"),
                    CLIPPING_MIN_LENGTH: opts.int("CLIPPING_MIN_LENGTH", 0)?,
                    READ1_TRIM: opts.int("READ1_TRIM", 0)?,
                    READ2_TRIM: opts.int("READ2_TRIM", 0)?,
                    READ1_MAX_BASES_TO_WRITE: opts
                        .opt("READ1_MAX_BASES_TO_WRITE")
                        .map(str::parse)
                        .transpose()?,
                    READ2_MAX_BASES_TO_WRITE: opts
                        .opt("READ2_MAX_BASES_TO_WRITE")
                        .map(str::parse)
                        .transpose()?,
                    QUALITY: opts.opt("QUALITY").map(str::parse).transpose()?,
                    INCLUDE_NON_PRIMARY_ALIGNMENTS: opts
                        .flag("INCLUDE_NON_PRIMARY_ALIGNMENTS", false),
                    tags: (tool == TO_TAGS).then(|| {
                        SamToFastqWithTags::new(
                            opts.all("SEQUENCE_TAG_GROUP"),
                            opts.all("QUALITY_TAG_GROUP"),
                            opts.all("TAG_GROUP_SEPERATOR"),
                            boxed("COMPRESS_OUTPUTS_PER_TAG_GROUP"),
                        )
                    }),
                };
                return {
                    let mut job = command;
                    job.doWork(input, &io)
                };
            }
            if tool == "DownsampleSam" {
                let mut io = io;
                io.reference =
                    DownsampleSam::makeReferenceArgumentCollection(opts.opt("REFERENCE_SEQUENCE"))
                        .getReferenceFile()?;
                let line = opts.command_line(&schema, tool, opts.legacy)?;
                let job = DownsampleSam {
                    strategy: opts.opt("STRATEGY").unwrap_or("ConstantMemory"),
                    probability: parse_native_double(opts.opt("PROBABILITY").unwrap_or("1"))?,
                    accuracy: parse_native_double(opts.opt("ACCURACY").unwrap_or("0.0001"))?,
                    seed: if opts.supplied.contains_key("RANDOM_SEED") {
                        opts.opt("RANDOM_SEED").map(str::parse).transpose()?
                    } else {
                        Some(1)
                    },
                    metrics: opts.opt("METRICS_FILE"),
                    started,
                    program: NativeCommandLine {
                        name: tool,
                        command: &line,
                        legacy: opts.legacy,
                    },
                };
                job.doWork(input, opts.req("OUTPUT")?, &io)?;
                return Ok(0);
            }
            if tool == "MergeSamFiles" {
                MergeSamFiles {
                    sort_order: opts.opt("SORT_ORDER").unwrap_or("coordinate"),
                    assume_sorted: opts.flag("ASSUME_SORTED", false),
                    merge_sequence_dictionaries: opts.flag("MERGE_SEQUENCE_DICTIONARIES", false),
                    use_threading: opts.flag("USE_THREADING", false),
                    comments: opts.all("COMMENT"),
                    intervals: opts.opt("INTERVALS"),
                }
                .doWork(opts.all("INPUT"), opts.req("OUTPUT")?, &io)?;
                return Ok(0);
            }

            if tool == "FixMateInformation" {
                let job = FixMateInformation {
                    assume_sorted: opts.flag("ASSUME_SORTED", false),
                    add_mate_cigar: opts.flag("ADD_MATE_CIGAR", true),
                    ignore_missing_mates: opts.flag("IGNORE_MISSING_MATES", true),
                };
                job.doWork(
                    &opts.values["INPUT"],
                    opts.opt("OUTPUT"),
                    opts.opt("SORT_ORDER"),
                    &io,
                )?;
                return Ok(0);
            }
            if tool == "RevertOriginalBaseQualitiesAndAddMateCigar" {
                let mut job = RevertOriginalBaseQualitiesAndAddMateCigar::new(
                    io,
                    opts.opt("CREATE_INDEX")
                        .map(|_| opts.flag("CREATE_INDEX", true)),
                    opts.opt("CREATE_MD5_FILE")
                        .map(|_| opts.flag("CREATE_MD5_FILE", true)),
                );
                job.restore = opts.flag("RESTORE_ORIGINAL_QUALITIES", true);
                job.limit = opts.int("MAX_RECORDS_TO_EXAMINE", 10000)?;
                job.log = matches!(opts.opt("VERBOSITY").unwrap_or("INFO"), "INFO" | "DEBUG");
                job.doWork(input, opts.req("OUTPUT")?, opts.opt("SORT_ORDER"))?;
                return Ok(0);
            }
            if tool == "SplitSamByLibrary" {
                return SplitSamByLibrary::doWork(input, opts.opt("OUTPUT").unwrap_or("."), &io);
            }
            if tool == "ViewSam" {
                let selection = Selection {
                    header_only: opts.flag("HEADER_ONLY", false),
                    records_only: opts.flag("RECORDS_ONLY", false),
                    unmapped: Selection::status(
                        opts.opt("ALIGNMENT_STATUS").unwrap_or("All"),
                        "Aligned",
                        "Unaligned",
                    )?,
                    failed: Selection::status(
                        opts.opt("PF_STATUS").unwrap_or("All"),
                        "PF",
                        "NonPF",
                    )?,
                    intervals: opts.opt("INTERVAL_LIST"),
                };
                ViewSam::doWork(input, &selection, &io)?;
                return Ok(0);
            }
            let output = opts.req("OUTPUT")?;
            match tool {
                "ReorderSam" => {
                    return ReorderSam {
                        allow_incomplete_dict_concordance: opts
                            .flag("ALLOW_INCOMPLETE_DICT_CONCORDANCE", false),
                        allow_contig_length_discordance: opts
                            .flag("ALLOW_CONTIG_LENGTH_DISCORDANCE", false),
                        log_dictionaries: matches!(
                            opts.opt("VERBOSITY").unwrap_or("INFO"),
                            "DEBUG" | "INFO"
                        ),
                    }
                    .doWorkWithStatus(
                        input,
                        opts.req("SEQUENCE_DICTIONARY")?,
                        output,
                        &io,
                    );
                }
                "GatherBamFiles" => GatherBamFiles::doWork(&opts.values["INPUT"], output, &io)?,
                "ReplaceSamHeader" => ReplaceSamHeader::doWorkWithAsyncWriter(
                    input,
                    opts.req("HEADER")?,
                    output,
                    &io,
                    opts.host == Host::Gatk,
                )?,
                "SplitSamByNumberOfReads" => {
                    SplitSamByNumberOfReads::doWork(input, output, opts.split_options()?, &io)?;
                }
                "AddOATag" => AddOATag::doWork(input, output, opts.opt("INTERVAL_LIST"), &io)?,
                "SetNmMdAndUqTags" | "SetNmAndUqTags" => {
                    if SetNmMdAndUqTags::requiresReference() && io.reference.is_none() {
                        return Err("REFERENCE_SEQUENCE is required".into());
                    }
                    let fix = if tool == "SetNmAndUqTags" {
                        SetNmAndUqTags::doWork
                    } else {
                        SetNmMdAndUqTags::doWork
                    };
                    fix(
                        input,
                        output,
                        &io,
                        opts.flag("IS_BISULFITE_SEQUENCE", false),
                        opts.flag("SET_ONLY_UQ", false),
                    )?;
                }
                "AddOrReplaceReadGroups" => {
                    let tags = opts
                        .values
                        .iter()
                        .filter(|(k, _)| k.starts_with("RG") || k.as_str() == "SORT_ORDER")
                        .filter_map(|(k, v)| v.first().map(|s| (k.clone(), s.clone())))
                        .collect();
                    AddOrReplaceReadGroups::doWork(input, output, &tags, &io)?;
                }
                "CleanSam" if null_log_level => CleanSam::doWorkWithNullLog(input, output, &io)?,
                "CleanSam" => CleanSam::doWork(input, output, &io)?,
                "SortSam" => {
                    let order = SortOrder::new(opts.req("SORT_ORDER")?)?;
                    if null_log_level {
                        SortSam::beforeNullLog(input, output, order, &io)?;
                        return Err(log_error.into());
                    }
                    SortSam::doWork(input, output, order, &io)?
                }
                _ => SamFormatConverter::doWork(input, output, &io)?,
            }
        }
        "BamIndexStats" => BamIndexStats::doWork(opts.req("INPUT")?)?,
        _ => return Err(format!("Unsupported standalone command {tool}").into()),
    }
    Ok(0)
}
// An invalid argument is still an argument. Match the UTF-8 Java launcher,
// which replaces a malformed surrogate sequence with a single U+FFFD.
/// Decode a native argument with the same UTF-8 replacement rules as Java.
pub fn decode_argument(arg: std::ffi::OsString) -> String {
    arg.into_string().unwrap_or_else(|raw| {
        let mut bytes = raw.as_encoded_bytes();
        let mut decoded = String::with_capacity(bytes.len());
        while let Some(i) = bytes
            .windows(2)
            .position(|b| b[0] == 0xed && b[1] & 0xe0 == 0xa0)
        {
            decoded.push_str(&String::from_utf8_lossy(&bytes[..i]));
            decoded.push('\u{fffd}');
            bytes = &bytes[i + 2..];
            if bytes.first().is_some_and(|b| b & 0xc0 == 0x80) {
                bytes = &bytes[1..];
            }
        }
        decoded.push_str(&String::from_utf8_lossy(bytes));
        decoded
    })
}

/// Run the native binary with OS arguments and return its exit code.
pub fn run_os(args: impl Iterator<Item = std::ffi::OsString>) -> i32 {
    run(args.map(decode_argument))
}

pub fn run(args: impl Iterator<Item = String>) -> i32 {
    let args: Vec<String> = args.collect();
    if matches!(args.as_slice(),[flag] if flag=="--list-tools") {
        for tool in TOOLS {
            println!("{}\t{}", tool.name, tool.route.as_str());
        }
        return 0;
    }
    PicardCommandLine::launch(&args, |name, rest| {
        let tool = crate::tool::find(TOOLS, name)
            .ok_or_else(|| format!("Missing registry entry for {name}"))?;
        if tool.route != crate::tool::Route::Native {
            eprintln!("{name}: standalone Rust implementation is pending");
            return Ok(69);
        }
        execute(name, rest).map_err(|err| format!("{name}: {err}").into())
    })
    .unwrap_or_else(|e| {
        eprintln!("{e}");
        1
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn alignment_tools_accept_null_verbosity_in_both_hosts() {
        for tool in ["CleanSam", "SortSam", "BuildBamIndex"] {
            let schema = ArgSchema::embedded_for(tool).unwrap();
            for host in [Host::Picard, Host::Gatk] {
                for legacy in [false, true] {
                    let mut args: Vec<String> = if legacy {
                        [
                            "INPUT=in.sam",
                            "OUTPUT=out.sam",
                            "QUIET=true",
                            "VERBOSITY=null",
                        ]
                        .iter()
                        .map(|s| s.to_string())
                        .collect()
                    } else {
                        [
                            "--INPUT",
                            "in.sam",
                            "--OUTPUT",
                            "out.sam",
                            "--QUIET",
                            "true",
                            "--VERBOSITY",
                            "null",
                        ]
                        .iter()
                        .map(|s| s.to_string())
                        .collect()
                    };
                    if tool == "SortSam" {
                        if legacy {
                            args.push("SORT_ORDER=coordinate".to_owned());
                        } else {
                            args.extend(["--SORT_ORDER".to_owned(), "coordinate".to_owned()]);
                        }
                    }
                    let opts = Options::parse_for(&schema, tool, &args, legacy, host).unwrap();
                    assert!(opts.supplied.contains_key("VERBOSITY"));
                    assert_eq!(opts.opt("VERBOSITY"), None);
                    assert!(opts.flag("QUIET", false));
                }
            }
        }
    }

    #[test]
    fn reorder_integer_diagnostics_match_both_parser_styles() {
        let schema = ArgSchema::embedded_for("ReorderSam").unwrap();
        for host in [Host::Picard, Host::Gatk] {
            for legacy in [false, true] {
                for (key, value, legacy_message, modern_message) in [
                    (
                        "COMPRESSION_LEVEL",
                        "2147483648",
                        "Problem constructing Integer from the string '2147483648'.",
                        "Argument COMPRESSION_LEVEL has a bad value: 2147483648. Failure constructing 'Integer' from the string '2147483648'.",
                    ),
                    (
                        "MAX_RECORDS_IN_RAM",
                        "oops",
                        "Problem constructing Integer from the string 'oops'.",
                        "Argument MAX_RECORDS_IN_RAM has a bad value: oops. Failure constructing 'Integer' from the string 'oops'.",
                    ),
                    (
                        "MAX_RECORDS_IN_RAM",
                        "-2147483649",
                        "Problem constructing Integer from the string '-2147483649'.",
                        "Argument MAX_RECORDS_IN_RAM has a bad value: -2147483649. Failure constructing 'Integer' from the string '-2147483649'.",
                    ),
                ] {
                    let args = if legacy {
                        vec![format!("{key}={value}")]
                    } else {
                        vec![format!("--{key}"), value.to_owned()]
                    };
                    let error = Options::parse_for(&schema, "ReorderSam", &args, legacy, host)
                        .err()
                        .expect("invalid integer must be rejected");
                    assert_eq!(
                        error.to_string(),
                        if legacy {
                            legacy_message
                        } else {
                            modern_message
                        }
                    );
                }
                for value in ["5", "+5", "\u{0665}"] {
                    let mut args = if legacy {
                        vec![format!("COMPRESSION_LEVEL={value}")]
                    } else {
                        vec!["--COMPRESSION_LEVEL".to_owned(), value.to_owned()]
                    };
                    if legacy {
                        args.extend(
                            [
                                "INPUT=in.sam",
                                "OUTPUT=out.sam",
                                "SEQUENCE_DICTIONARY=ref.dict",
                            ]
                            .iter()
                            .map(|s| s.to_string()),
                        );
                    } else {
                        args.extend(
                            [
                                "--INPUT",
                                "in.sam",
                                "--OUTPUT",
                                "out.sam",
                                "--SEQUENCE_DICTIONARY",
                                "ref.dict",
                            ]
                            .iter()
                            .map(|s| s.to_string()),
                        );
                    }
                    let opts =
                        Options::parse_for(&schema, "ReorderSam", &args, legacy, host).unwrap();
                    assert_eq!(opts.opt("COMPRESSION_LEVEL"), Some("5"));
                }
            }
        }
    }

    #[test]
    fn embedded_cli_rows_match_the_complete_schema() {
        let full = ArgSchema::parse(ARG_SCHEMA).unwrap();
        for tool in TOOLS {
            let part = ArgSchema::embedded_for(tool.name).unwrap();
            assert_eq!(part.tool(tool.name), full.tool(tool.name), "{}", tool.name);
            assert_eq!(part.picard_jar_sha256, full.picard_jar_sha256);
            assert_eq!(part.source_sha256, full.source_sha256);
        }
    }

    #[test]
    #[cfg(unix)]
    fn argument_decoding_matches_java_utf8_replacements() {
        use std::os::unix::ffi::OsStringExt;
        let decode = |s: &[u8]| decode_argument(std::ffi::OsString::from_vec(s.to_vec()));
        assert_eq!(decode(b"caf\xe9"), "caf\u{fffd}");
        assert_eq!(decode(b"z\xed\xa0\x80y"), "z\u{fffd}y");
        assert_eq!(decode("café".as_bytes()), "café");
        assert_eq!(decode(b"\xe0\x80\x80"), "\u{fffd}\u{fffd}\u{fffd}");
    }

    fn parse_export(tool: &str, parser: ParserKind, args: &[&str]) -> Result<Prepared, String> {
        let mut cli = CliProgram {
            tool,
            schema: Some(ArgSchema::embedded_for(tool).unwrap()),
            options: None,
            prepared: None,
        };
        let args = args.iter().copied().map(String::from).collect::<Vec<_>>();
        cli.parse_options(parser, &args)
            .map_err(|e| e.to_string())?;
        cli.prepared
            .ok_or_else(|| "missing prepared export".to_owned())
    }

    #[test]
    fn basecalls_fastq_preserves_lane_order_and_explicit_nulls() {
        let args = [
            "-B",
            "basecalls",
            "-L",
            "3",
            "-L",
            "1",
            "-RS",
            "10T",
            "-O",
            "out",
            "--RUN_BARCODE",
            "null",
            "--ADAPTERS_TO_CHECK",
            "null",
        ];
        let Prepared::Fastq(export) = parse_export(BCL_FASTQ, ParserKind::Modern, &args).unwrap()
        else {
            panic!("wrong export")
        };
        assert_eq!(export.args.LANE, Some(vec![3, 1]));
        assert_eq!(export.args.READ_STRUCTURE.as_deref(), Some("10T"));
        assert!(export.RUN_BARCODE.is_none());
        assert!(export.ADAPTERS_TO_CHECK.as_ref().unwrap().is_empty());
    }

    #[test]
    fn basecalls_export_rejects_conflicting_outputs_before_reading_files() {
        let args = [
            "B=basecalls",
            "L=1",
            "RS=10T",
            "RUN_BARCODE=run",
            "O=out",
            "MULTIPLEX_PARAMS=params",
        ];
        let err = parse_export(BCL_FASTQ, ParserKind::Legacy, &args)
            .err()
            .unwrap();
        assert!(
            err.contains("OUTPUT_PREFIX") && err.contains("MULTIPLEX_PARAMS"),
            "{err}"
        );
        let args = [
            "--OUTPUT",
            "out.sam",
            "--LIBRARY_PARAMS",
            "libraries",
            "-B",
            "basecalls",
            "-L",
            "1",
            "-RS",
            "10T",
            "--RUN_BARCODE",
            "run",
            "--SEQUENCING_CENTER",
            "center",
        ];
        let err = parse_export(BCL_SAM, ParserKind::Modern, &args)
            .err()
            .unwrap();
        assert!(
            err.contains("OUTPUT") && err.contains("LIBRARY_PARAMS"),
            "{err}"
        );
    }

    #[test]
    fn basecalls_sam_preserves_default_and_cleared_platform() {
        let mut args = vec![
            "B=basecalls",
            "L=1",
            "RS=10T",
            "O=out.sam",
            "RUN_BARCODE=run",
            "ALIAS=sample",
            "SEQUENCING_CENTER=center",
        ];
        let Prepared::Sam(export) = parse_export(BCL_SAM, ParserKind::Legacy, &args).unwrap()
        else {
            panic!("wrong export")
        };
        assert_eq!(export.PLATFORM.as_deref(), Some("ILLUMINA"));
        args.push("PLATFORM=null");
        let Prepared::Sam(export) = parse_export(BCL_SAM, ParserKind::Legacy, &args).unwrap()
        else {
            panic!("wrong export")
        };
        assert!(export.PLATFORM.is_none());
    }

    #[test]
    fn basecalls_run_start_uses_legacy_java_date_syntax() {
        assert_eq!(parse_run_start("Jan 1 1970 00:00:00 GMT"), Some(0));
        assert_eq!(parse_run_start("01/01/1970 10:00 +1000"), Some(0));
        assert_eq!(parse_run_start("Wed Dec 31 16:00:00 PST 1969"), Some(0));
        assert_eq!(parse_run_start("01-Jan-1970 12:00 am UTC"), Some(0));
        assert_eq!(parse_run_start("1970-01-01T00:00:00Z"), None);
        assert_eq!(parse_run_start("1970-01-01"), None);
    }

    #[test]
    fn required_options_follow_picard_parser_selection() {
        fn parse(tool: &str, parser: ParserKind, args: &[&str]) -> Result<bool, String> {
            let mut cli = CliProgram {
                tool,
                schema: Some(ArgSchema::embedded_for(tool).unwrap()),
                options: None,
                prepared: None,
            };
            let args = args.iter().copied().map(String::from).collect::<Vec<_>>();
            cli.parse_options(parser, &args)
                .map(|launch| launch.run)
                .map_err(|e| e.to_string())
        }
        use ParserKind::{Legacy, Modern};
        for (tool, flag) in [
            ("AccumulateVariantCallingMetrics", "INPUT"),
            ("MakeVcfSampleNameMap", "INPUT"),
            ("VcfToAdpc", "VCF"),
        ] {
            assert!(
                parse(tool, Modern, &["-O", "out"])
                    .unwrap_err()
                    .contains(flag)
            );
            assert_eq!(parse(tool, Modern, &["--help"]), Ok(false));
        }
        for tool in ["AccumulateVariantCallingMetrics", "MakeVcfSampleNameMap"] {
            assert!(
                parse(tool, Legacy, &["O=out"])
                    .unwrap_err()
                    .contains("INPUT")
            );
        }
        assert!(
            parse("ViewSam", Modern, &["-I", "input"])
                .unwrap_err()
                .contains("ALIGNMENT_STATUS")
        );
        assert!(
            parse(
                "ViewSam",
                Modern,
                &["--INPUT", "input", "--ALIGNMENT_STATUS", "All"]
            )
            .unwrap_err()
            .contains("PF_STATUS")
        );
        assert_eq!(parse("ViewSam", Legacy, &["I=input"]), Ok(true));
        assert_eq!(
            parse("VcfToAdpc", Legacy, &["O=out", "SF=samples", "NMF=count"]),
            Ok(true)
        );
    }

    #[test]
    fn hiseq_checks_required_fields_before_temporary_directory_setup() {
        for (kind, args, expected) in [
            (
                ParserKind::Legacy,
                ["B=absent", "O=out", "TMP_DIR=unused", "N_CYCLES=-1"],
                "Option 'LANE' is required.",
            ),
            (
                ParserKind::Modern,
                ["--OUTPUT", "out", "--TMP_DIR", "unused"],
                "Argument BASECALLS_DIR was missing: Argument 'BASECALLS_DIR' is required",
            ),
        ] {
            let mut cli = CliProgram {
                tool: HISEQ_COMMAND,
                schema: Some(ArgSchema::embedded_for(HISEQ_COMMAND).unwrap()),
                options: None,
                prepared: None,
            };
            let err = cli
                .parse_options(kind, &args.map(String::from))
                .err()
                .unwrap();
            assert_eq!(err.to_string(), expected);
            assert!(cli.options.is_none());
        }
    }

    #[test]
    fn hiseq_validation_precedes_header_and_compression_setup() {
        let mut cli = CliProgram {
            tool: HISEQ_COMMAND,
            schema: Some(ArgSchema::embedded_for(HISEQ_COMMAND).unwrap()),
            options: None,
            prepared: None,
        };
        let state = CommandLineProgram::new(HISEQ_COMMAND, &cli, ParserSession::environment());
        let args = [
            "B=bad\npath",
            "O=out",
            "L=1",
            "P=2",
            "N_CYCLES=-1",
            "COMPRESSION_LEVEL=10",
        ];
        let launch = cli
            .parse_options(ParserKind::Legacy, &args.map(String::from))
            .unwrap();
        assert!(launch.run);
        let errors = cli.customCommandLineValidation(&state).unwrap().unwrap();
        assert_eq!(
            errors,
            [
                "Number of Cycles to look at must be greater than 0",
                "PROB_EXPLICIT_READS must be a probability, i.e., 0 <= PROB_EXPLICIT_READS <= 1"
            ]
        );

        fn unused_encoder(
            _: bool,
            _: &mut dyn FnMut() -> Result<i32, String>,
        ) -> Result<i32, String> {
            panic!("invalid options must stop before encoding")
        }
        let mut gatk = GatkProgram {
            cli,
            encoder: Some(unused_encoder),
        };
        assert_eq!(
            gatk.customCommandLineValidation(&state).unwrap(),
            Some(errors)
        );
    }

    #[test]
    fn native_help_documents_every_argument_once() {
        let schema = ArgSchema::parse(ARG_SCHEMA).unwrap();
        for t in TOOLS
            .iter()
            .filter(|t| t.route == crate::tool::Route::Native)
        {
            let all = command_help(&schema, t.name, true).unwrap();
            let visible = command_help(&schema, t.name, false).unwrap();
            assert!(visible.contains(&format!("USAGE: {} [arguments]", t.name)));
            assert!(visible.contains("Version:3.5.0"));
            for d in schema.tool(t.name) {
                let label = if d.long == "SAM_FILES" {
                    String::from("--POSITIONAL")
                } else {
                    format!("--{}", d.long)
                };
                let count = |s: &str| {
                    // Wrapped usage examples can start a line with an option.
                    // Only the sections after the version declare arguments.
                    s.split_once("Version:3.5.0\n")
                        .expect("version precedes the argument sections")
                        .1
                        .lines()
                        .filter(|line| line.split([',', ' ']).next() == Some(label.as_str()))
                        .count()
                };
                assert_eq!(count(&all), 1, "{} {label}", t.name);
                let hidden = matches!(
                    (t.name, d.long.as_str()),
                    ("BedToIntervalList", "DROP_MISSING_CONTIGS")
                        | (
                            "ExtractFingerprint"
                                | "IdentifyContaminant"
                                | "CalculateFingerprintMetrics"
                                | "CrosscheckFingerprints"
                                | "CrosscheckReadGroupFingerprints",
                            "TEST_INPUT_READABILITY"
                        )
                );
                assert_eq!(count(&visible), usize::from(!hidden), "{} {label}", t.name);
            }
        }
    }
    #[test]
    fn flow_help_retains_experimental_notice_and_advanced_flags() {
        let schema = ArgSchema::parse(ARG_SCHEMA).unwrap();
        let text = command_help(&schema, "CollectQualityYieldMetricsFlow", false).unwrap();
        assert!(text.starts_with("\n\n**EXPERIMENTAL FEATURE"));
        let advanced = text.split_once("Advanced Arguments:").unwrap().1;
        assert!(advanced.contains("--flow-fill-empty-bins-value <Double>"));
        assert!(advanced.contains("--flow-ignore-t0-tag <Boolean>"));
    }
    #[test]
    fn registry_matches_program_properties() {
        use rupicard_core::helpers::h_discover::PROGRAMS;
        assert_eq!(PROGRAMS.len(), TOOLS.len());
        for p in PROGRAMS {
            let tool = crate::tool::find(TOOLS, p.name).unwrap();
            assert_eq!(tool.group, p.properties.unwrap().group);
            if tool.route == crate::tool::Route::Native {
                // FifoBuffer accepts no arguments and then waits on stdin. Exercise its
                // registered dispatch through a deterministic constructor error instead.
                let args = match tool.name {
                    "FifoBuffer" => vec!["BUFFER_SIZE=-1".to_string()],
                    _ => Vec::new(),
                };
                let result = execute(tool.name, &args).unwrap_err();
                if tool.name == "FifoBuffer" {
                    assert!(result.to_string().contains("NegativeArraySizeException"));
                }
                assert!(
                    !result
                        .to_string()
                        .contains("Unsupported standalone command"),
                    "{}",
                    tool.name
                );
            }
        }
    }
    fn options(tool: &str, args: &[&str]) -> NativeResult<Options> {
        Options::parse(
            &ArgSchema::parse(ARG_SCHEMA)?,
            tool,
            &args.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
        )
    }
    #[test]
    fn library_complexity_preserves_defaults_and_nulls() {
        let schema = ArgSchema::parse(ARG_SCHEMA).unwrap();
        assert_eq!(schema.tool(ELC).len(), 29);
        for (key, kind) in [("MAX_GROUP_RATIO", "Integer"), ("MAX_DIFF_RATE", "Double")] {
            let legacy = options(ELC, &["I=a", "O=b", &format!("{key}=invalid")]);
            let modern = options(ELC, &["-I", "a", "-O", "b", &format!("--{key}"), "invalid"]);
            for (result, old_syntax) in [(legacy, true), (modern, false)] {
                assert_eq!(
                    result.err().unwrap().to_string(),
                    mate_number_error(key, kind, "invalid", old_syntax)
                );
            }
        }
        let legacy = options(ELC, &["I=a", "I=b", "O=c"]).unwrap();
        assert_eq!(legacy.all("INPUT"), ["a", "b"]);
        let line = legacy.command_line(&schema, ELC, true).unwrap();
        assert!(line.contains("INPUT=[a, b] OUTPUT=c    MIN_IDENTICAL_BASES=5 MAX_DIFF_RATE=0.03"));
        assert!(line.contains("MAX_RECORDS_IN_RAM=1139853"));
        assert!(options(ELC, &["O=c"]).is_ok());
        assert!(options(ELC, &["-O", "c"]).is_err());
        assert!(options(ELC, &["I=a", "O=null"]).is_err());
        let modern = options(ELC, &["-I", "a", "-O", "null", "--READ_NAME_REGEX", "null"]).unwrap();
        assert_eq!(modern.opt("OUTPUT"), None);
        assert_eq!(modern.mate_option(ELC, "READ_NAME_REGEX"), None);
    }
    #[test]
    fn mate_commands_preserve_inherited_defaults_and_metadata() {
        let schema = ArgSchema::parse(ARG_SCHEMA).unwrap();
        for (name, count) in [(MARK_DUPLICATES, 52), (SIMPLE_MATE, 52), (UMI_MATE, 56)] {
            let mut args = vec!["I=a", "I=b", "O=out.bam", "M=metrics", "CO=x", "CO=y"];
            if name == UMI_MATE {
                args.push("UMI_METRICS=umi");
            }
            let parsed = options(name, &args).unwrap();
            assert_eq!(parsed.all("INPUT"), ["a", "b"]);
            assert_eq!(parsed.all("COMMENT"), ["x", "y"]);
            let line = parsed.command_line(&schema, name, true).unwrap();
            assert_eq!(schema.tool(name).len(), count);
            assert!(
                line.contains("INPUT=[a, b] OUTPUT=out.bam METRICS_FILE=metrics COMMENT=[x, y]")
            );
            assert!(line.contains("DUPLICATE_SCORING_STRATEGY=SUM_OF_BASE_QUALITIES"));
            assert!(line.contains(&format!("PROGRAM_GROUP_NAME={name}")));
            assert!(line.contains("CLEAR_DT=true DUPLEX_UMI=false"));
            assert!(line.contains("ADD_PG_TAG_TO_READS=true"));
            assert_eq!(line.contains("UMI_TAG_NAME=RX"), name == UMI_MATE);
            assert_eq!(
                parsed.mate_option(name, "READ_NAME_REGEX"),
                Some(ReadNameParser::DEFAULT_READ_NAME_REGEX)
            );
            assert_eq!(
                parsed.mate_option(name, "PROGRAM_RECORD_ID"),
                Some("MarkDuplicates")
            );
            for d in schema.tool(name) {
                if d.has_default && !d.special {
                    assert!(line.contains(&format!("{}=", d.long)), "{}", d.long);
                }
            }
        }
    }

    #[test]
    fn mate_commands_distinguish_null_and_validate_unused_inherited_options() {
        let schema = ArgSchema::parse(ARG_SCHEMA).unwrap();
        let parsed = options(
            UMI_MATE,
            &[
                "-I",
                "a",
                "--OUTPUT",
                "b",
                "-M",
                "c",
                "--UMI_METRICS_FILE",
                "d",
                "--PROGRAM_RECORD_ID",
                "null",
                "--READ_NAME_REGEX",
                "null",
                "-DS",
                "null",
                "--UMI_TAG_NAME",
                "null",
                "--REMOVE_DUPLICATES",
                "--REMOVE_DUPLICATES",
            ],
        )
        .unwrap();
        for key in [
            "PROGRAM_RECORD_ID",
            "READ_NAME_REGEX",
            "DUPLICATE_SCORING_STRATEGY",
            "UMI_TAG_NAME",
        ] {
            assert_eq!(parsed.mate_option(UMI_MATE, key), None);
        }
        assert!(parsed.flag("REMOVE_DUPLICATES", false));
        let line = parsed.command_line(&schema, UMI_MATE, false).unwrap();
        assert!(line.contains(
            "--UMI_METRICS_FILE d  --INPUT a --OUTPUT b --METRICS_FILE c --REMOVE_DUPLICATES true"
        ));
        assert!(!line.contains("--READ_NAME_REGEX"));
        assert!(options(UMI_MATE, &["I=a", "O=b", "M=c"]).is_err());
        for extra in [
            vec!["AS=false", "ASO=coordinate"],
            vec!["DS=random"],
            vec!["TAGGING_POLICY=all"],
            vec!["FLOW_DUP_STRATEGY=other"],
            vec!["MAX_OPTICAL_DUPLICATE_SET_SIZE=9223372036854775808"],
            vec!["SORTING_COLLECTION_SIZE_RATIO=bad"],
        ] {
            let mut args = vec!["I=a", "O=b", "M=c"];
            args.extend(extra);
            assert!(options(SIMPLE_MATE, &args).is_err());
        }
    }

    #[test]
    fn compare_sams_requires_two_positional_files() {
        for args in [
            vec!["x"],
            vec!["x", "x", "x"],
            vec!["x", "SAM_FILES=y"],
            vec!["--SAM_FILES", "x", "y"],
            vec!["x", "y", "I=z"],
        ] {
            assert!(options("CompareSAMs", &args).is_err());
        }
        let schema = ArgSchema::parse(ARG_SCHEMA).unwrap();
        for (args, legacy) in [
            (vec!["x", "O=z", "y"], true),
            (vec!["-O", "z", "x", "y"], false),
        ] {
            let parsed = options("CompareSAMs", &args).unwrap();
            assert_eq!(parsed.all("SAM_FILES"), ["x", "y"]);
            assert_eq!(parsed.opt("OUTPUT"), Some("z"));
            let line = parsed.command_line(&schema, "CompareSAMs", legacy).unwrap();
            assert!(line.starts_with("CompareSAMs x y "));
            assert!(!line.contains("SAM_FILES"));
            assert!(line.contains(if legacy {
                "LOW_MQ_THRESHOLD=3"
            } else {
                "--LOW_MQ_THRESHOLD 3"
            }));
        }
        assert!(
            options("CompareSAMs", &["--help"])
                .unwrap()
                .flag("help", false)
        );
        for args in [
            vec!["x", "y", "--COMPARE_MQ", "false", "--COMPARE_MQ"],
            vec!["x", "y", "--COMPARE_MQ", "--COMPARE_MQ", "false"],
        ] {
            assert!(
                !options("CompareSAMs", &args)
                    .unwrap()
                    .flag("COMPARE_MQ", true)
            );
        }
        assert!(
            options("CompareSAMs", &["x", "y", "--COMPARE_MQ", "--COMPARE_MQ"])
                .unwrap()
                .flag("COMPARE_MQ", false)
        );
        assert!(
            options(
                "CompareSAMs",
                &["x", "y", "--COMPARE_MQ", "false", "--COMPARE_MQ", "false"]
            )
            .is_err()
        );
    }

    #[test]
    fn same_input() {
        for args in [
            &["I=a=b"][..],
            &["--INPUT", "a=b"],
            &["-I", "a=b"],
            &["input=a=b"],
        ] {
            assert_eq!(
                options("NormalizeFasta", args)
                    .unwrap()
                    .req("INPUT")
                    .unwrap(),
                "a=b"
            );
        }
    }
    #[test]
    fn scalar_alias_conflicts() {
        assert!(options("BuildBamIndex", &["-I", "a", "--INPUT", "b"]).is_err());
        assert!(options("ExtractSequences", &["I=a"]).is_err());
    }
    #[test]
    fn no_newline_in_command_header() {
        let args = [
            "-I",
            "absent.bam",
            "-O",
            "output.bam",
            "-C",
            "first\nsecond",
        ]
        .map(str::to_owned);
        let err = execute("AddCommentsToBam", &args).unwrap_err().to_string();
        assert_eq!(err, "Supplied String contains illegal character '\n'.");
    }
    #[test]
    fn flags_do_not_intercept_values() {
        let hidden = options("BedToIntervalList", &["--showHidden", "--help"]).unwrap();
        assert!(hidden.flag("showHidden", false) && hidden.flag("help", false));
        let command = "IntervalListTools";
        let values = options(
            command,
            &["-I", "reads", "--COMMENT", "--version", "--help", "false"],
        )
        .unwrap();
        assert_eq!(values.opt("COMMENT"), Some("--version"));
        assert!(!values.flag("help", true));
        assert!(!values.flag("version", false));
        assert!(
            options(command, &["--version", "--arguments_file", "absent"])
                .unwrap()
                .flag("version", false)
        );
        assert!(
            options(command, &["--help", "n"])
                .unwrap()
                .flag("help", false)
        );
        assert!(options(command, &["--INPUT=reads"]).is_err());
        assert!(options(command, &["-I", "reads", "O=out"]).is_err());
        assert!(options(command, &["I=reads", "-O", "out"]).is_err());
        assert!(options(command, &["VERSION=true"]).is_err());
        assert!(options(command, &["--UNIQUE", "no"]).is_err());
        assert!(
            !options(command, &["UNIQUE=no"])
                .unwrap()
                .flag("UNIQUE", true)
        );
    }
    #[test]
    fn null_resets_collections_and_empty_comments_are_values() {
        let tool = "IntervalListTools";
        for args in [
            &["I=x", "COMMENT=a", "COMMENT=null", "COMMENT=b"][..],
            &[
                "-I",
                "x",
                "--COMMENT",
                "a",
                "--COMMENT",
                "null",
                "--COMMENT",
                "b",
            ],
        ] {
            let parsed = options(tool, args).unwrap();
            assert_eq!(parsed.all("COMMENT"), ["b"]);
        }
        assert_eq!(
            options(tool, &["I=x", "COMMENT="]).unwrap().all("COMMENT"),
            [""]
        );
        assert!(options(tool, &["-I", "a", "-I", "null", "-I", "b"]).is_err());
        assert!(options(tool, &["PADDING=2147483648"]).is_err());
    }
    #[test]
    fn argument_files_and_list_names() {
        use std::fs;
        let root = std::env::temp_dir().join(format!(
            "rupicard-arg-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir(&root).unwrap();
        let listing = root.join("in.list");
        let modern = root.join("params.txt");
        let old = root.join("legacy.txt");
        fs::write(&listing, "# names\n first \nsecond with spaces\n").unwrap();
        fs::write(
            &modern,
            format!(
                "--arguments_file {}\n-I {}\n--COMMENT first\n-O output\n",
                modern.display(),
                listing.display()
            ),
        )
        .unwrap();
        fs::write(&old, "I=input\nOTHER=value\nO=original\n").unwrap();
        let tool = "IntervalListTools";
        let shown = modern.to_str().unwrap();
        let parsed = options(tool, &["--arguments_file", shown, "--COMMENT", "last"]).unwrap();
        assert_eq!(parsed.all("INPUT"), ["first", "second with spaces"]);
        assert_eq!(parsed.all("COMMENT"), ["first", "last"]);
        let header = parsed
            .interval_command_line(&ArgSchema::parse(ARG_SCHEMA).unwrap(), false)
            .unwrap();
        assert!(header.contains(listing.to_str().unwrap()));
        assert!(!header.contains("second with spaces"));
        assert!(options(tool, &["--arguments_file", shown, "-O", "another"]).is_err());
        let legacy = format!("OPTIONS_FILE={}", old.display());
        assert_eq!(
            options(tool, &[&legacy, "O=another"])
                .unwrap()
                .opt("OUTPUT"),
            Some("another")
        );
        assert!(options(tool, &["O=another", &legacy]).is_err());
        fs::remove_dir_all(root).unwrap();
    }
    #[test]
    fn negative_value_and_flag() {
        let o = options(
            "NormalizeFasta",
            &[
                "--TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE",
                "--LINE_LENGTH",
                "-8",
            ],
        )
        .unwrap();
        assert!(o.flag("TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE", false));
        assert_eq!(o.int("LINE_LENGTH", 100).unwrap(), -8);
    }
}

#[cfg(test)]
mod bait_designer_tests {
    use super::*;
    #[test]
    fn bait_designer_native_arguments_and_nullable_primers() {
        let schema = ArgSchema::embedded_for("BaitDesigner").unwrap();
        let args = [
            "--TARGETS",
            "targets.interval_list",
            "-R",
            "reference.fasta",
            "--DESIGN_NAME",
            "design",
            "--DESIGN_STRATEGY",
            "CenteredConstrained",
            "--LEFT_PRIMER",
            "null",
            "--RIGHT_PRIMER",
            "aCG",
        ]
        .map(str::to_owned);
        let opts = Options::parse_for(&schema, "BaitDesigner", &args, false, Host::Gatk).unwrap();
        let job = bait_designer_options(&opts).unwrap();
        assert_eq!(job.strategy, DesignStrategy::CenteredConstrained);
        assert_eq!(job.left_primer, None);
        assert_eq!(job.right_primer.as_deref(), Some("aCG"));
        assert!(job.fill_pools && job.merge_nearby_targets && job.output_agilent_files);
        assert_eq!(job.bait_size, 120);
        assert!(
            command_help_for(&schema, "BaitDesigner", false, Host::Gatk)
                .unwrap()
                .contains("CenteredConstrained")
        );
        let null_name = [
            "--TARGETS",
            "targets.interval_list",
            "-R",
            "reference.fasta",
            "--DESIGN_NAME",
            "null",
            "--OUTPUT_DIRECTORY",
            "design",
            "--POOL_SIZE",
            "0",
        ]
        .map(str::to_owned);
        let parsed =
            Options::parse_for(&schema, "BaitDesigner", &null_name, false, Host::Gatk).unwrap();
        assert!(parsed.supplied.contains_key("DESIGN_NAME"));
        assert_eq!(bait_designer_options(&parsed).unwrap().design_name, None);
    }
}
