//! Commands of the Java package `picard.sam.markduplicates`: from the parsed arguments to the command's Rust type.

use crate::cli::command::{Command, Values, alignment_io, command, late_alignment_io, validated};
use crate::cli::commands::{ELC, MARK_DUPLICATES, MATE_CIGAR, SIMPLE_MATE, UMI_MATE};
use rupicard_core::helpers::{exceptions, hts_records::AlignmentIo};
use rupicard_core::picard::analysis::single_pass_sam_program::SinglePassSamProgram;
use rupicard_core::picard::cmdline::command_line_program::{CommandLineProgram, NativeResult};
use rupicard_core::picard::sam::fastq_to_sam::FastqToSam;
use rupicard_core::picard::sam::markduplicates::check_duplicate_marking::{
    CheckDuplicateMarking, Mode as DuplicateMode,
};
use rupicard_core::picard::sam::markduplicates::collect_duplicate_metrics::CollectDuplicateMetrics;
use rupicard_core::picard::sam::markduplicates::estimate_library_complexity::EstimateLibraryComplexity;
use rupicard_core::picard::sam::markduplicates::mark_duplicates::{
    MarkDuplicates, ScoringStrategy,
};
use rupicard_core::picard::sam::markduplicates::mark_duplicates_for_flow_argument_collection::{
    FLOW_DUPLICATE_SELECTION_STRATEGY as FlowStrategy, MarkDuplicatesForFlowArgumentCollection,
};
use rupicard_core::picard::sam::markduplicates::mark_duplicates_with_mate_cigar::MarkDuplicatesWithMateCigar;
use rupicard_core::picard::sam::markduplicates::simple_mark_duplicates_with_mate_cigar::SimpleMarkDuplicatesWithMateCigar;
use rupicard_core::picard::sam::markduplicates::umi_aware_mark_duplicates_with_mate_cigar::UmiAwareMarkDuplicatesWithMateCigar;
use rupicard_core::picard::sam::markduplicates::util::{
    abstract_mark_duplicates_command_line_program::AbstractMarkDuplicatesCommandLineProgram,
    optical_duplicate_finder::OpticalDuplicateFinder,
};

/// Binds the arguments of a command of this package.
pub(in crate::cli) fn bind(tool: &'static str, a: Values) -> NativeResult<Box<dyn Command>> {
    Ok(match tool {
        ELC => {
            let mut job = EstimateLibraryComplexity::new();
            job.inputs = a.list("INPUT")?;
            job.output = a.nullable("OUTPUT")?;
            job.optical.READ_NAME_REGEX = a.nullable("READ_NAME_REGEX")?;
            job.optical.OPTICAL_DUPLICATE_PIXEL_DISTANCE =
                a.get("OPTICAL_DUPLICATE_PIXEL_DISTANCE")?;
            job.optical.MAX_OPTICAL_DUPLICATE_SET_SIZE = a.get("MAX_OPTICAL_DUPLICATE_SET_SIZE")?;
            job.min_identical_bases = a.get("MIN_IDENTICAL_BASES")?;
            job.max_diff_rate = a.get("MAX_DIFF_RATE")?;
            job.min_mean_quality = a.get("MIN_MEAN_QUALITY")?;
            job.max_group_ratio = a.get("MAX_GROUP_RATIO")?;
            job.max_read_length = a.get("MAX_READ_LENGTH")?;
            job.min_group_count = a.get("MIN_GROUP_COUNT")?;
            job.barcode_tag = a.nullable("BARCODE_TAG")?;
            job.read_one_barcode_tag = a.nullable("READ_ONE_BARCODE_TAG")?;
            job.read_two_barcode_tag = a.nullable("READ_TWO_BARCODE_TAG")?;
            validated(
                job,
                |job| Ok(job.customCommandLineValidation()),
                |mut job, state| {
                    job.tmp_dirs = state.TMP_DIR.clone();
                    // Java unboxes a null limit after it has checked the inputs. The
                    // command finds the null in the settings for reading.
                    if let Some(limit) = state.MAX_RECORDS_IN_RAM {
                        job.max_records_in_ram = limit;
                    }
                    job.io = late_alignment_io(state);
                    job.headers = state.getMetricsFile();
                    job.doWork()
                },
            )
        }
        _ => command(move |state| run(tool, a, state)),
    })
}

/// The arguments that MarkDuplicates and MarkDuplicatesWithMateCigar have in common.
fn shared(
    a: &Values,
    state: &CommandLineProgram,
    inputs: Vec<String>,
    io: &AlignmentIo,
    assume: Option<&str>,
) -> NativeResult<AbstractMarkDuplicatesCommandLineProgram> {
    Ok(AbstractMarkDuplicatesCommandLineProgram {
        inputs,
        reference: io.reference.clone(),
        stringency: io.stringency()?,
        assume_sort_order: assume.map(FastqToSam::parse_order).transpose()?,
        assume_sorted: false,
        program_record_id: a.nullable("PROGRAM_RECORD_ID")?,
        program_group_name: a.nullable("PROGRAM_GROUP_NAME")?,
        program_group_version: a.nullable("PROGRAM_GROUP_VERSION")?,
        program_group_command_line: a.nullable("PROGRAM_GROUP_COMMAND_LINE")?,
        version: Some(state.getVersion().to_owned()),
        command_line: Some(state.getCommandLine().unwrap_or_default().to_owned()),
        ..Default::default()
    })
}
fn optical_duplicate_finder(a: &Values) -> NativeResult<OpticalDuplicateFinder> {
    Ok(OpticalDuplicateFinder::with_limit(
        a.nullable("READ_NAME_REGEX")?,
        a.get("OPTICAL_DUPLICATE_PIXEL_DISTANCE")?,
        a.get("MAX_OPTICAL_DUPLICATE_SET_SIZE")?,
        true,
    ))
}

/// The commands without their own validation.
fn run(tool: &str, a: Values, state: &CommandLineProgram) -> NativeResult<i32> {
    match tool {
        MARK_DUPLICATES | MATE_CIGAR | SIMPLE_MATE | UMI_MATE => {
            let inputs: Vec<String> = a.list("INPUT")?;
            if inputs.is_empty() {
                return Err(Box::new(exceptions::error(
                    "java.lang.IndexOutOfBoundsException",
                    "Index 0 out of bounds for length 0",
                )));
            }
            let io = late_alignment_io(state);
            let assume = if a.get("ASSUME_SORTED")? {
                Some("coordinate")
            } else {
                a.nullable("ASSUME_SORT_ORDER")?
            };
            if tool == MATE_CIGAR {
                let mut job = MarkDuplicatesWithMateCigar::default();
                job.shared = shared(&a, state, inputs, &io, assume)?;
                job.headers = state.getMetricsFile();
                job.io = io;
                job.comments = a.list("COMMENT")?;
                job.output = a.get("OUTPUT")?;
                job.metrics = a.get("METRICS_FILE")?;
                job.scoring = a.constant("DUPLICATE_SCORING_STRATEGY", ScoringStrategy::valueOf)?;
                job.optical_duplicate_finder = optical_duplicate_finder(&a)?;
                job.minimum_distance = a.get("MINIMUM_DISTANCE")?;
                job.block_size = a.get("BLOCK_SIZE")?;
                job.skip_pairs_with_no_mate_cigar = a.get("SKIP_PAIRS_WITH_NO_MATE_CIGAR")?;
                job.remove_duplicates = a.get("REMOVE_DUPLICATES")?;
                job.add_pg_tag_to_reads = a.get("ADD_PG_TAG_TO_READS")?;
                job.tmp_dirs = state.TMP_DIR.clone();
                return job.doWork();
            }
            if tool == MARK_DUPLICATES {
                let mut job = MarkDuplicates::new();
                job.shared = shared(&a, state, inputs, &io, assume)?;
                job.headers = state.getMetricsFile();
                job.io = io;
                job.comments = a.list("COMMENT")?;
                job.output = a.get("OUTPUT")?;
                job.metrics = a.get("METRICS_FILE")?;
                job.scoring = a.constant("DUPLICATE_SCORING_STRATEGY", ScoringStrategy::valueOf)?;
                job.optical_duplicate_finder = optical_duplicate_finder(&a)?;
                job.flow_arguments = MarkDuplicatesForFlowArgumentCollection {
                    FLOW_MODE: a.get("FLOW_MODE")?,
                    FLOW_DUP_STRATEGY: a.constant("FLOW_DUP_STRATEGY", |value| {
                        let mut strategies = FlowStrategy::values().into_iter();
                        let strategy = strategies.find(|strategy| strategy.name() == value);
                        strategy.ok_or("FLOW_DUPLICATE_SELECTION_STRATEGY")
                    })?,
                    FLOW_USE_END_IN_UNPAIRED_READS: a.get("FLOW_USE_END_IN_UNPAIRED_READS")?,
                    FLOW_USE_UNPAIRED_CLIPPED_END: a.get("FLOW_USE_UNPAIRED_CLIPPED_END")?,
                    FLOW_UNPAIRED_END_UNCERTAINTY: a.get("FLOW_UNPAIRED_END_UNCERTAINTY")?,
                    FLOW_UNPAIRED_START_UNCERTAINTY: a.get("FLOW_UNPAIRED_START_UNCERTAINTY")?,
                    FLOW_SKIP_FIRST_N_FLOWS: a.get("FLOW_SKIP_FIRST_N_FLOWS")?,
                    FLOW_Q_IS_KNOWN_END: a.get("FLOW_Q_IS_KNOWN_END")?,
                    FLOW_EFFECTIVE_QUALITY_THRESHOLD: a.get("FLOW_EFFECTIVE_QUALITY_THRESHOLD")?,
                };
                job.barcode_tag = a.nullable("BARCODE_TAG")?;
                job.read_one_barcode_tag = a.nullable("READ_ONE_BARCODE_TAG")?;
                job.read_two_barcode_tag = a.nullable("READ_TWO_BARCODE_TAG")?;
                job.molecular_identifier_tag = a.nullable("MOLECULAR_IDENTIFIER_TAG")?;
                job.tagging_policy = a.nullable("TAGGING_POLICY")?;
                job.duplex_umi = a.get("DUPLEX_UMI")?;
                job.remove_duplicates = a.get("REMOVE_DUPLICATES")?;
                job.remove_sequencing_duplicates = a.get("REMOVE_SEQUENCING_DUPLICATES")?;
                job.clear_dt = a.get("CLEAR_DT")?;
                job.tag_duplicate_set_members = a.get("TAG_DUPLICATE_SET_MEMBERS")?;
                job.add_pg_tag_to_reads = a.get("ADD_PG_TAG_TO_READS")?;
                job.max_file_handles = a.get("MAX_FILE_HANDLES_FOR_READ_ENDS_MAP")?;
                job.max_sequences = a.get("MAX_SEQUENCES_FOR_DISK_READ_ENDS_MAP")?;
                job.sorting_collection_size_ratio = a.get("SORTING_COLLECTION_SIZE_RATIO")?;
                job.tmp_dirs = state.TMP_DIR.clone();
                return job.doWork();
            }
            let mut simple = SimpleMarkDuplicatesWithMateCigar {
                inputs: &inputs,
                output: a.get("OUTPUT")?,
                metrics: a.get("METRICS_FILE")?,
                comments: a.texts("COMMENT")?,
                io,
                headers: state.getMetricsFile(),
                assume,
                scoring: a.nullable("DUPLICATE_SCORING_STRATEGY")?,
                remove: a.get("REMOVE_DUPLICATES")?,
                program_record_id: a.nullable("PROGRAM_RECORD_ID")?,
                regex: a.nullable("READ_NAME_REGEX")?,
                distance: a.get("OPTICAL_DUPLICATE_PIXEL_DISTANCE")?,
                max_set: a.get("MAX_OPTICAL_DUPLICATE_SET_SIZE")?,
            };
            if tool == UMI_MATE {
                UmiAwareMarkDuplicatesWithMateCigar {
                    simple,
                    umi_metrics: a.get("UMI_METRICS_FILE")?,
                    tag: a.nullable("UMI_TAG_NAME")?,
                    molecule: a.nullable("MOLECULAR_IDENTIFIER_TAG")?,
                    distance: a.get("MAX_EDIT_DISTANCE_TO_JOIN")?,
                    allow: a.get("ALLOW_MISSING_UMIS")?,
                    duplex: a.get("DUPLEX_UMI")?,
                }
                .doWork()?;
            } else {
                simple.doWork()?;
            }
        }
        "CheckDuplicateMarking" => {
            let mode = a.constant("MODE", DuplicateMode::parse)?;
            let io = alignment_io(state)?;
            return CheckDuplicateMarking::new(a.get("INPUT")?, a.nullable("OUTPUT")?, mode, io)
                .doWork();
        }
        "CollectDuplicateMetrics" => {
            let scan = SinglePassSamProgram {
                input: a.get("INPUT")?,
                io: alignment_io(state)?,
                assume_sorted: a.get("ASSUME_SORTED")?,
                stop_after: a.get("STOP_AFTER")?,
            };
            let file = state.getMetricsFile();
            let mut collector = CollectDuplicateMetrics::new(a.get("METRICS_FILE")?, &file);
            scan.doWork(&mut collector)?;
        }
        _ => return Err(format!("Unsupported standalone command {tool}").into()),
    }
    Ok(0)
}
