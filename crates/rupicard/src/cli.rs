//! Standalone commands. This entry point must never dispatch to the JVM.
use crate::{ARG_SCHEMA, argschema::ArgSchema, preflight, registry::TOOLS};
use rupicard_core::helpers::hts_records::AlignmentIo;
use rupicard_core::picard::analysis::{
    collect_jumping_library_metrics::CollectJumpingLibraryMetrics,
    collect_quality_yield_metrics::{CollectQualityYieldMetrics, metrics_file},
    collect_quality_yield_metrics_flow::CollectQualityYieldMetricsFlow,
    collect_quality_yield_metrics_snvq::CollectQualityYieldMetricsSNVQ,
    collect_umi_prevalence_metrics::CollectUmiPrevalenceMetrics,
    compare_metrics::CompareMetrics,
    single_pass_sam_program::SinglePassSamProgram,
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
use rupicard_core::picard::cmdline::command_line_program::{
    NativeCommandLine, native_double_text, parse_native_double,
};
use rupicard_core::picard::fastq::bam_to_bfq::BamToBfq;
use rupicard_core::picard::flow::flow_based_argument_collection::FlowBasedArgumentCollection;
use rupicard_core::picard::sam::add_comments_to_bam::AddCommentsToBam;
use rupicard_core::picard::sam::calculate_read_group_checksum::CalculateReadGroupChecksum;
use rupicard_core::picard::sam::downsample_sam::DownsampleSam;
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
    markduplicates::simple_mark_duplicates_with_mate_cigar::SimpleMarkDuplicatesWithMateCigar,
    markduplicates::umi_aware_mark_duplicates_with_mate_cigar::UmiAwareMarkDuplicatesWithMateCigar,
    reorder_sam::ReorderSam,
    replace_sam_header::ReplaceSamHeader,
    revert_original_base_qualities_and_add_mate_cigar::RevertOriginalBaseQualitiesAndAddMateCigar,
    sam_format_converter::SamFormatConverter,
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
use rupicard_core::picard::util::{
    interval_list::interval_list_scatter_mode::IntervalListScatterMode,
    interval_list_tools::{Action, IntervalListTools},
    scatter_intervals_by_ns::ScatterIntervalsByNs,
};
use rupicard_core::picard::{
    cmdline::{
        command_line_program::{NativeResult, configure_native, local_path},
        command_line_syntax_translater::report_syntax,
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

use rupicard_core::picard::cmdline::picard_command_line::PicardCommandLine;

use crate::argschema::ArgDef;
use std::{collections::HashSet, fs};

#[derive(Default)]
struct Options {
    values: BTreeMap<String, Vec<String>>,
    // Program records retain the path spellings and unexpanded list arguments.
    supplied: BTreeMap<String, Vec<String>>,
    options_files: Vec<String>,
    legacy: bool,
}

struct Argument<'a> {
    field: &'a ArgDef,
    raw: String,
    from_file: bool,
}
// Picard legacy syntax uses Java field names for the flow argument collection.
fn legacy_name(key: &str) -> &str {
    match key {
        "flow-ignore-t0-tag" => "IGNORET0TAG",
        "flow-fill-empty-bins-value" => "FILLINGVALUE",
        _ => key,
    }
}

const SIMPLE_MATE: &str = "SimpleMarkDuplicatesWithMateCigar";
const UMI_MATE: &str = "UmiAwareMarkDuplicatesWithMateCigar";

fn mate_command(tool: &str) -> bool {
    matches!(tool, SIMPLE_MATE | UMI_MATE)
}

// These tools inherit the complete MarkDuplicates argument collection. Even
// fields that are unused by Simple.doWork are parsed and appear in the header.
fn mate_default<'a>(tool: &'a str, key: &str) -> Option<&'a str> {
    Some(match key {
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
        "DUPLICATE_SCORING_STRATEGY" => "SUM_OF_BASE_QUALITIES",
        "PROGRAM_RECORD_ID" => "MarkDuplicates",
        "PROGRAM_GROUP_NAME" => tool,
        "READ_NAME_REGEX" => ReadNameParser::DEFAULT_READ_NAME_REGEX,
        "OPTICAL_DUPLICATE_PIXEL_DISTANCE" => "100",
        "MAX_OPTICAL_DUPLICATE_SET_SIZE" => "300000",
        _ => return None,
    })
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
        "CREATE_MD5_FILE" | "COMPRESSION_LEVEL" => "picard.cmdline.CommandLineProgram",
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
        "SORTING_COLLECTION_SIZE_RATIO" => {
            parse_native_double(raw).map_err(|_| mate_number_error(key, "Double", raw, legacy))?;
            return Ok(());
        }
        "MAX_OPTICAL_DUPLICATE_SET_SIZE" => {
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
            return Err(format!("Unrecognized option: {name}").into());
        };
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
fn modern_arguments<'a>(fields: &[&'a ArgDef], args: &[String]) -> NativeResult<Vec<Argument<'a>>> {
    let mut tokens = args.to_vec();
    let sam_files = fields.iter().copied().find(|f| f.long == "SAM_FILES");
    let mut loaded = HashSet::new();
    loop {
        let mut values = Vec::new();
        let mut positional = Vec::new();
        let mut implicit = HashSet::new();
        let mut rest = tokens.iter().peekable();
        while let Some(token) = rest.next() {
            if token == "-" && sam_files.is_some() {
                positional.push(token);
                continue;
            }
            if token == "--" && sam_files.is_some() {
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
            let display = if sam_files.is_some() { name } else { token };
            let field = lookup(fields, name, false)
                .ok_or_else(|| format!("{display} is not a recognized option"))?;
            // A required value may itself look like an option, including --help.
            let raw = if field.flag
                && !rest.peek().is_some_and(|v| {
                    v.eq_ignore_ascii_case("true") || v.eq_ignore_ascii_case("false")
                }) {
                // An implicit Boolean switch contributes no argument value to
                // Barclay. Repeated bare switches therefore still mean true.
                if (sam_files.is_some() || mate_command(&field.tool)) && !field.special {
                    implicit.insert(field.long.as_str());
                    continue;
                }
                String::from("true")
            } else {
                rest.next()
                    .ok_or_else(|| {
                        if sam_files.is_some() {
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
                if found.next().is_some() {
                    return Err(format!("Duplicate {flag} option").into());
                }
                if arg.raw.eq_ignore_ascii_case("true") {
                    return Ok(values
                        .into_iter()
                        .filter(|v| {
                            v.field.long == flag || (flag == "help" && v.field.long == "showHidden")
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
            let file = fs::read_to_string(&item.raw)
                .map_err(|e| format!("I/O error loading arguments file:{}: {e}", item.raw))?;
            for line in file.lines().filter(|s| !s.starts_with('#')) {
                prefix.extend(line.split_ascii_whitespace().map(str::to_owned));
            }
        }
        if prefix.is_empty() {
            if sam_files.is_some() || fields.first().is_some_and(|d| mate_command(&d.tool)) {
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
            } else if !positional.is_empty() {
                if fields.first().is_some_and(|d| mate_command(&d.tool)) {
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
    fn parse(schema: &ArgSchema, tool: &str, args: &[String]) -> NativeResult<Self> {
        let fields = schema.tool(tool);
        let legacy =
            args.iter().all(|t| !t.starts_with('-')) && args.iter().any(|t| t.contains('='));
        let mut parsed = Self {
            legacy,
            ..Self::default()
        };
        // Both parsers append to the annotation defaults until an explicit null.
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
        let arguments = if legacy {
            legacy_arguments(&fields, args, &mut parsed.options_files)?
        } else {
            modern_arguments(&fields, args)?
        };
        let mut explicit = HashSet::new();
        for Argument {
            field,
            raw,
            from_file,
        } in arguments
        {
            let key = &field.long;
            if !field.collection {
                if explicit.contains(key) {
                    if tool == "CompareSAMs" || mate_command(tool) {
                        if legacy {
                            return Err(format!(
                                "Option '{key}' cannot be specified more than once."
                            )
                            .into());
                        }
                        let label = field
                            .aliases
                            .first()
                            .map_or_else(|| key.clone(), |alias| format!("{alias}/{key}"));
                        return Err(format!("Illegal argument value: Argument '{label}' cannot be specified more than once.").into());
                    }
                    return Err(format!("{key} may only be specified once").into());
                }
                if !from_file {
                    explicit.insert(key);
                }
                parsed.values.remove(key);
                parsed.supplied.remove(key);
            }
            if raw == "null"
                && tool == "BamToBfq"
                && (key == "READ_CHUNK_SIZE" || (legacy && key == "INCLUDE_NON_PF_READS"))
            {
                parsed.supplied.insert(key.clone(), vec![raw]);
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
            if mate_command(tool) && !field.collection {
                if raw == "null" {
                    // A missing option and a supplied Java null produce different
                    // command lines, and nullable defaults must stay disabled.
                    let nullable = !field.flag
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
            if raw == "null" && key != "SAM_FILES" {
                if field.collection {
                    if !legacy && key == "INPUT" {
                        if mate_command(tool) {
                            return Err(r#"Non "null" value must be provided for 'I/INPUT'"#.into());
                        }
                        return Err("Non-null value required for INPUT".into());
                    }
                    parsed.values.remove(key);
                    parsed.supplied.insert(key.clone(), Vec::new());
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
                }
                continue;
            }
            let raw = if field.java_type == "java.lang.Integer" {
                raw.parse::<i32>()
                    .map_err(|e|match (tool,legacy){
                        (SIMPLE_MATE | UMI_MATE, _) => mate_number_error(key, "Integer", &raw, legacy),
                        ("CompareSAMs",true)=>format!("Problem constructing Integer from the string '{raw}'."),
                        ("CompareSAMs",false)=>format!("Argument {key} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'."),
                        _=>format!("Invalid integer for {key}: {e}")
                    })?
                    .to_string()
            } else if field.flag {
                raw.eq_ignore_ascii_case("true").to_string()
            } else {
                raw
            };
            let expand = !legacy
                && field.collection
                && !field.special
                && (raw.ends_with(".list") || raw.ends_with(".args"));
            if expand {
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
        if tool == "FindMendelianViolations" {
            for (key, _) in FindMendelianViolations::CHROMOSOMES {
                let ordered = FindMendelianViolations::ordered_values(parsed.all(key));
                if let Some(values) = parsed.supplied.get_mut(key) {
                    values.clone_from(&ordered);
                }
                parsed.values.insert(key.to_owned(), ordered);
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
            required.extend(["OUTPUT", "METRICS_FILE"]);
            for key in required {
                if parsed.opt(key).is_none() {
                    if parsed.supplied.contains_key(key) {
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
        Ok(parsed)
    }
    fn push_value(&mut self, tool: &str, field: &ArgDef, raw: &str) -> NativeResult<()> {
        let value = if raw.is_empty() && field.java_type.ends_with("HtsPath") {
            String::from(".")
        } else if tool != "CompareMetrics"
            && !((matches!(tool, "CompareSAMs" | "CheckDuplicateMarking") || mate_command(tool))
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
                                    "FindMendelianViolations" | "CompareMetrics" | "CompareSAMs"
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
                        "java.lang.Double" => native_double_text(parse_native_double(value)?),
                        "java.lang.Long" => value.parse::<i64>()?.to_string(),
                        _ => value.clone(),
                    });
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
                let value = match key {
                    _ if mate_command(tool)
                        && let Some(value) = mate_default(tool, key) =>
                    {
                        value
                    }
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
                    "STOP_AFTER" | "PADDING" | "BREAK_BANDS_AT_MULTIPLES_OF" => "0",
                    "USE_ORIGINAL_QUALITIES" | "ASSUME_SORTED"
                        if matches!(
                            tool,
                            "CollectQualityYieldMetrics"
                                | "CollectQualityYieldMetricsSNVQ"
                                | "CollectQualityYieldMetricsFlow"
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
                    "COMPRESSION_LEVEL" => "5",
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
/// The descriptions are Picard documentation. Names, argument types and aliases come
/// from the same schema used for parsing. Shared options carry one description per variant.
fn command_help(schema: &ArgSchema, tool: &str, show_hidden: bool) -> NativeResult<String> {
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
        "USAGE: {tool} [arguments]\n\n{}\nVersion:3.5.0\n",
        decode(summary)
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
            writeln!(out, "{label:<30}{}\n", decode(body))?;
        }
    }
    Ok(out)
}

fn execute(tool: &str, args: &[String]) -> NativeResult<i32> {
    let started = std::time::SystemTime::now();
    let schema = ArgSchema::parse(ARG_SCHEMA)?;
    report_syntax(tool, args);
    let opts = Options::parse(&schema, tool, args)?;
    // These requests finish in argument parsing, before the program creates any files.
    if opts.flag("help", false) {
        eprint!(
            "{}",
            command_help(&schema, tool, opts.flag("showHidden", false))?
        );
        return Ok(1);
    }
    if opts.flag("version", false) {
        eprintln!("Version:3.5.0");
        return Ok(1);
    }
    // CommandLineProgram.instanceMain constructs a StringHeader before starting any tool.
    if args.iter().any(|arg| arg.contains('\n')) {
        return Err("Supplied String contains illegal character '\n'.".into());
    }
    if mate_command(tool) {
        if opts.supplied.contains_key("VERBOSITY") && opts.opt("VERBOSITY").is_none() {
            return Err(r#"java.lang.NullPointerException: Cannot invoke "htsjdk.samtools.util.Log$LogLevel.ordinal()" because "htsjdk.samtools.util.Log.globalLogLevel" is null"#.into());
        }
        if opts.supplied.contains_key("VALIDATION_STRINGENCY")
            && opts.opt("VALIDATION_STRINGENCY").is_none()
        {
            return Err(
                "java.lang.IllegalArgumentException: null validationStringency not allowed".into(),
            );
        }
    }
    if !matches!(
        opts.opt("VERBOSITY").unwrap_or("INFO"),
        "DEBUG" | "INFO" | "WARNING" | "ERROR"
    ) {
        return Err("Invalid VERBOSITY".into());
    }
    let policy = opts.opt("VALIDATION_STRINGENCY").unwrap_or("STRICT");
    configure_native(policy, opts.int("COMPRESSION_LEVEL", 5)?)?;
    if tool == "ExtractSequences" && ExtractSequences::requiresReference() {
        opts.req("REFERENCE_SEQUENCE")?;
    }
    match tool {
        SIMPLE_MATE | UMI_MATE => {
            // The parser records the input spelling for the command header.
            // Resolve file URIs only for the actual reader.
            let inputs = opts
                .all("INPUT")
                .iter()
                .map(|s| -> NativeResult<String> {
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
                headers: metrics_file(&opts.command_line(&schema, tool, opts.legacy)?, started)?,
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
            command.headers =
                metrics_file(&opts.command_line(&schema, tool, opts.legacy)?, started)?;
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
                headers: metrics_file(&opts.command_line(&schema, tool, opts.legacy)?, started)?,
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
            let file = metrics_file(&opts.command_line(&schema, tool, opts.legacy)?, started)?;
            let mut collector = CollectDuplicateMetrics::new(opts.req("METRICS_FILE")?, &file);
            scan.doWork(&mut collector)?;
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
                file: metrics_file(&opts.command_line(&schema, tool, opts.legacy)?, started)?,
            };
            collector.doWork()?;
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
                headers: metrics_file(&opts.command_line(&schema, tool, opts.legacy)?, started)?,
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
                headers: metrics_file(&opts.command_line(&schema, tool, opts.legacy)?, started)?,
                alternate: opts.opt("ALTERNATE_QUALITY_ATTRIBUTE").map(str::to_owned),
                secondary: opts.flag("INCLUDE_SECONDARY_ALIGNMENTS", false),
                supplementary: opts.flag("INCLUDE_SUPPLEMENTAL_ALIGNMENTS", false),
                histogram: opts.flag("INCLUDE_BQ_HISTOGRAM", false),
                collector: None,
            };
            scan.doWork(&mut collector)?;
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
                headers: metrics_file(&opts.command_line(&schema, tool, opts.legacy)?, started)?,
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
        "BuildBamIndex" => BuildBamIndex::doWork(
            opts.req("INPUT")?,
            opts.opt("OUTPUT"),
            opts.opt("REFERENCE_SEQUENCE"),
            policy,
        )?,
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
                &metrics_file(&opts.command_line(&schema, tool, opts.legacy)?, started)?,
            );
        }
        "CreateVerifyIDIntensityContaminationMetricsFile" => {
            return CreateVerifyIDIntensityContaminationMetricsFile::doWork(
                opts.req("INPUT")?,
                opts.req("OUTPUT")?,
                &metrics_file(&opts.command_line(&schema, tool, opts.legacy)?, started)?,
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
                headers: metrics_file(&opts.command_line(&schema, tool, opts.legacy)?, started)?,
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
                headers: metrics_file(&opts.command_line(&schema, tool, opts.legacy)?, started)?,
            }
            .doWork();
        }
        "AccumulateVariantCallingMetrics" => {
            return AccumulateVariantCallingMetrics {
                input: opts.all("INPUT"),
                output: opts.req("OUTPUT")?,
                headers: metrics_file(&opts.command_line(&schema, tool, opts.legacy)?, started)?,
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
                headers: metrics_file(&opts.command_line(&schema, tool, opts.legacy)?, started)?,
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
                headers: metrics_file(&opts.command_line(&schema, tool, opts.legacy)?, started)?,
                snp_counter: Default::default(),
                indel_counter: Default::default(),
            };
            return job.doWork();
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
            return job.doWork(
                opts.all("INPUT"),
                opts.req("OUTPUT")?,
                opts.opt("SEQUENCE_DICTIONARY"),
                opts.int("MAX_RECORDS_IN_RAM", 500_000)?,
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
        "DownsampleSam"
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
            let io = AlignmentIo {
                reference: opts.opt("REFERENCE_SEQUENCE").map(Into::into),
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
                "ReorderSam" => ReorderSam {
                    allow_incomplete_dict_concordance: opts
                        .flag("ALLOW_INCOMPLETE_DICT_CONCORDANCE", false),
                    allow_contig_length_discordance: opts
                        .flag("ALLOW_CONTIG_LENGTH_DISCORDANCE", false),
                    log_dictionaries: matches!(
                        opts.opt("VERBOSITY").unwrap_or("INFO"),
                        "DEBUG" | "INFO"
                    ),
                }
                .doWork(input, opts.req("SEQUENCE_DICTIONARY")?, output, &io)?,
                "GatherBamFiles" => GatherBamFiles::doWork(&opts.values["INPUT"], output, &io)?,
                "ReplaceSamHeader" => {
                    ReplaceSamHeader::doWork(input, opts.req("HEADER")?, output, &io)?
                }
                "SplitSamByNumberOfReads" => {
                    if opts.opt("SPLIT_TO_N_READS").is_some()
                        && opts.opt("SPLIT_TO_N_FILES").is_some()
                    {
                        return Err(
                            "SPLIT_TO_N_READS and SPLIT_TO_N_FILES cannot be used together".into(),
                        );
                    }
                    let split = SplitOptions {
                        files: opts.int("SPLIT_TO_N_FILES", 0)?,
                        reads: opts.int("SPLIT_TO_N_READS", 0)?,
                        total: opts
                            .opt("TOTAL_READS_IN_INPUT")
                            .map(str::parse)
                            .transpose()?
                            .unwrap_or(0),
                        prefix: opts.opt("OUT_PREFIX").unwrap_or("shard"),
                    };
                    SplitSamByNumberOfReads::doWork(input, output, split, &io)?;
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
                "CleanSam" => CleanSam::doWork(input, output, &io)?,
                "SortSam" => {
                    SortSam::doWork(input, output, SortOrder::new(opts.req("SORT_ORDER")?)?, &io)?
                }
                _ => SamFormatConverter::doWork(input, output, &io)?,
            }
        }
        "BamIndexStats" => BamIndexStats::doWork(opts.req("INPUT")?)?,
        _ => return Err(format!("Unsupported standalone command {tool}").into()),
    }
    Ok(0)
}
/// Runs the native binary and returns the process exit code.
pub fn run(args: impl Iterator<Item = String>) -> i32 {
    let args: Vec<String> = args.collect();
    if matches!(args.as_slice(),[flag] if flag=="--list-tools") {
        for tool in TOOLS {
            println!("{}\t{}", tool.name, tool.route.as_str());
        }
        return 0;
    }
    PicardCommandLine::main(&args, |name, rest| {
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
                let hidden = t.name == "BedToIntervalList" && d.long == "DROP_MISSING_CONTIGS";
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
    fn mate_commands_preserve_inherited_defaults_and_metadata() {
        let schema = ArgSchema::parse(ARG_SCHEMA).unwrap();
        for (name, count) in [(SIMPLE_MATE, 52), (UMI_MATE, 56)] {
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
