//! Commands of the Java package `picard.sam`: from the parsed arguments to the command's Rust type.

use crate::cli::command::{
    Command, Values, alignment_io, command, late_alignment_io, policy, reference_file, validated,
    writer_io,
};
use crate::cli::commands::{SAM_ERROR, TILE_SAMPLE, TO_FASTQ, TO_TAGS};
use rupicard_core::helpers::hts_records::AlignmentIo;
use rupicard_core::helpers::lifecycle::err_println;
use rupicard_core::picard::cmdline::command_line_program::{
    CommandLineProgram, NativeCommandLine, NativeResult,
};
use rupicard_core::picard::sam::add_comments_to_bam::AddCommentsToBam;
use rupicard_core::picard::sam::add_oa_tag::AddOATag;
use rupicard_core::picard::sam::add_or_replace_read_groups::AddOrReplaceReadGroups;
use rupicard_core::picard::sam::bam_index_stats::BamIndexStats;
use rupicard_core::picard::sam::build_bam_index::BuildBamIndex;
use rupicard_core::picard::sam::calculate_read_group_checksum::CalculateReadGroupChecksum;
use rupicard_core::picard::sam::check_terminator_block::CheckTerminatorBlock;
use rupicard_core::picard::sam::clean_sam::CleanSam;
use rupicard_core::picard::sam::compare_sa_ms::CompareSAMs;
use rupicard_core::picard::sam::create_sequence_dictionary::CreateSequenceDictionary;
use rupicard_core::picard::sam::downsample_sam::DownsampleSam;
use rupicard_core::picard::sam::fastq_to_sam::FastqToSam;
use rupicard_core::picard::sam::fix_mate_information::FixMateInformation;
use rupicard_core::picard::sam::gather_bam_files::GatherBamFiles;
use rupicard_core::picard::sam::merge_sam_files::MergeSamFiles;
use rupicard_core::picard::sam::position_based_downsample_sam::PositionBasedDownsampleSam;
use rupicard_core::picard::sam::reorder_sam::ReorderSam;
use rupicard_core::picard::sam::replace_sam_header::ReplaceSamHeader;
use rupicard_core::picard::sam::revert_original_base_qualities_and_add_mate_cigar::RevertOriginalBaseQualitiesAndAddMateCigar;
use rupicard_core::picard::sam::sam_error_metric::collect_sam_error_metrics::CollectSamErrorMetrics;
use rupicard_core::picard::sam::sam_error_metric::error_type::ErrorType;
use rupicard_core::picard::sam::sam_error_metric::read_base_stratification::Stratifier;
use rupicard_core::picard::sam::sam_format_converter::SamFormatConverter;
use rupicard_core::picard::sam::sam_to_fastq::SamToFastq;
use rupicard_core::picard::sam::sam_to_fastq_with_tags::SamToFastqWithTags;
use rupicard_core::picard::sam::set_nm_and_uq_tags::SetNmAndUqTags;
use rupicard_core::picard::sam::set_nm_md_and_uq_tags::SetNmMdAndUqTags;
use rupicard_core::picard::sam::sort_sam::{SortOrder, SortSam};
use rupicard_core::picard::sam::split_sam_by_library::SplitSamByLibrary;
use rupicard_core::picard::sam::split_sam_by_number_of_reads::{
    SplitOptions, SplitSamByNumberOfReads,
};
use rupicard_core::picard::sam::util::sam_comparison_argument_collection::SAMComparisonArgumentCollection;
use rupicard_core::picard::sam::view_sam::{Selection, ViewSam};

/// Binds the arguments of a command of this package.
pub(in crate::cli) fn bind(tool: &'static str, a: Values) -> NativeResult<Box<dyn Command>> {
    Ok(match tool {
        "RevertSam" => {
            use rupicard_core::picard::sam::revert_sam::{FileType, RevertSam};
            let unique = |field: &str| -> NativeResult<Vec<&'static str>> {
                let mut tags = Vec::new();
                for tag in a.texts(field)? {
                    if !tags.contains(&tag.as_str()) {
                        tags.push(tag.as_str());
                    }
                }
                Ok(tags)
            };
            let job = RevertSam {
                io: AlignmentIo::default(),
                input: a.get("INPUT")?,
                output: a.nullable("OUTPUT")?,
                output_map: a.nullable("OUTPUT_MAP")?,
                split: a.get("OUTPUT_BY_READGROUP")?,
                clips: a.get("RESTORE_HARDCLIPS")?,
                file_type: a.constant("OUTPUT_BY_READGROUP_FILE_FORMAT", FileType::new)?,
                order: a.get_constant(
                    "SORT_ORDER",
                    FastqToSam::parse_order,
                    FastqToSam::parse_order("unsorted")?,
                )?,
                restore: a.get("RESTORE_ORIGINAL_QUALITIES")?,
                dedup: a.get("REMOVE_DUPLICATE_INFORMATION")?,
                unmap: a.get("REMOVE_ALIGNMENT_INFORMATION")?,
                clear: a.texts("ATTRIBUTE_TO_CLEAR")?,
                reverse: unique("ATTRIBUTE_TO_REVERSE")?,
                complement: unique("ATTRIBUTE_TO_REVERSE_COMPLEMENT")?,
                sanitizing: a.get("SANITIZE")?,
                keep_first: a.get("KEEP_FIRST_DUPLICATE")?,
                max_discard: a.get("MAX_DISCARD_FRACTION")?,
                sample: a.nullable("SAMPLE_ALIAS")?,
                library: a.nullable("LIBRARY_NAME")?,
                warnings: 0,
            };
            validated(
                job,
                |job| job.customCommandLineValidation(),
                |mut job, state| {
                    job.io = alignment_io(state)?;
                    job.doWork()
                },
            )
        }
        SAM_ERROR => {
            let mut c = CollectSamErrorMetrics::default();
            c.INPUT = a.get("INPUT")?;
            c.OUTPUT = a.concatenated("OUTPUT")?.into();
            c.REFERENCE_SEQUENCE = a.nullable("REFERENCE_SEQUENCE")?;
            c.ERROR_METRICS = a.list("ERROR_METRICS")?;
            c.ERROR_VALUE = a.constant("ERROR_VALUE", |v| ErrorType::valueOf(Some(v)))?;
            c.STRATIFIER_VALUE = a.constant("STRATIFIER_VALUE", Stratifier::valueOf)?;
            c.VCF = a.nullable("VCF")?;
            c.INTERVALS = a.list("INTERVALS")?;
            c.MIN_MAPPING_Q = a.get("MIN_MAPPING_Q")?;
            c.MIN_BASE_Q = a.get("MIN_BASE_Q")?;
            c.PRIOR_Q = a.get("PRIOR_Q")?;
            c.MAX_LOCI = a.get("MAX_LOCI")?;
            c.LONG_HOMOPOLYMER = a.get("LONG_HOMOPOLYMER")?;
            c.LOCATION_BIN_SIZE = a.get("LOCATION_BIN_SIZE")?;
            c.PROBABILITY = a.get("PROBABILITY")?;
            c.PROGRESS_STEP_INTERVAL = a.get("PROGRESS_STEP_INTERVAL")?;
            c.INTERVAL_ITERATOR = a.get("INTERVAL_ITERATOR")?;
            c.FILE_EXTENSION = a.concatenated("FILE_EXTENSION")?.into();
            validated(
                c,
                |c| Ok(c.customCommandLineValidation()),
                |mut c, state| {
                    policy(state)?;
                    c.headers = state.getMetricsFile();
                    c.doWork()
                },
            )
        }
        "FilterSamReads" => {
            use rupicard_core::picard::sam::filter_sam_reads::{Filter, FilterSamReads};
            let job = FilterSamReads {
                input: a.get("INPUT")?,
                output: a.get("OUTPUT")?,
                filter: match a.late("FILTER") {
                    Ok(name) => Ok(Filter::new(name)?),
                    Err(null) => Err(null),
                },
                io: AlignmentIo::default(),
                read_list: a.nullable("READ_LIST_FILE")?,
                intervals: a.nullable("INTERVAL_LIST")?,
                javascript: a.nullable("JAVASCRIPT_FILE")?,
                tag: a.nullable("TAG")?,
                tag_values: a.texts("TAG_VALUE")?,
                sort_order: a.constant("SORT_ORDER", FastqToSam::parse_order)?,
                write_reads_files: a.get("WRITE_READS_FILES")?,
            };
            validated(
                job,
                |job| Ok(job.customCommandLineValidation()),
                |mut job, state| {
                    job.io = late_alignment_io(state);
                    job.doWork()
                },
            )
        }
        "ValidateSamFile" => {
            use rupicard_core::picard::sam::validate_sam_file::ValidateSamFile;
            let job = ValidateSamFile {
                input: a.late_nullable("INPUT"),
                output: a.late_nullable("OUTPUT"),
                reference: None,
                summary: a.nullable("MODE")?.map(|mode: &str| mode == "SUMMARY"),
                ignore: ValidateSamFile::ignored(a.texts("IGNORE")?)?,
                max_output: a.nullable("MAX_OUTPUT")?,
                ignore_warnings: a.get("IGNORE_WARNINGS")?,
                validate_index: a.get("VALIDATE_INDEX")?,
                index_validation_stringency: a.concatenated("INDEX_VALIDATION_STRINGENCY")?.into(),
                bisulfite: a.get("IS_BISULFITE_SEQUENCED")?,
                max_temp_files: a.get("MAX_OPEN_TEMP_FILES")?,
                skip_mate: a.get("SKIP_MATE_VALIDATION")?,
            };
            validated(
                job,
                |job| Ok(job.customCommandLineValidation()),
                |mut job, state| {
                    job.reference = state.REFERENCE_SEQUENCE.clone();
                    job.doWork()
                },
            )
        }
        "CreateSequenceDictionary" => {
            let mut job = CreateSequenceDictionary::new();
            job.input = a.late_nullable("REFERENCE");
            job.output = a.nullable("OUTPUT")?;
            job.uri = a.nullable("URI")?;
            job.assembly = a.nullable("GENOME_ASSEMBLY")?;
            job.species = a.nullable("SPECIES")?;
            job.alt_names = a.nullable("ALT_NAMES")?;
            job.limit = a.get("NUM_SEQUENCES")?;
            job.truncate = a.get("TRUNCATE_NAMES_AT_WHITESPACE")?;
            validated(
                job,
                CreateSequenceDictionary::customCommandLineValidation,
                |mut job, state| {
                    job.md5 = state.CREATE_MD5_FILE;
                    job.doWork()?;
                    Ok(0)
                },
            )
        }
        "MergeBamAlignment" => {
            use rupicard_core::picard::sam::{
                abstract_alignment_merger::UnmappingReadStrategy as Unmap,
                merge_bam_alignment::{
                    MergeBamAlignment, PairOrientation, PrimaryAlignmentStrategy, SortOrder,
                },
            };
            let job = MergeBamAlignment {
                io: AlignmentIo::default(),
                unmapped: a.get("UNMAPPED_BAM")?,
                output: a.get("OUTPUT")?,
                aligned: a.list("ALIGNED_BAM")?,
                read1: a.list("READ1_ALIGNED_BAM")?,
                read2: a.list("READ2_ALIGNED_BAM")?,
                program_id: a.nullable("PROGRAM_RECORD_ID")?,
                program_version: a.nullable("PROGRAM_GROUP_VERSION")?,
                program_command: a.nullable("PROGRAM_GROUP_COMMAND_LINE")?,
                program_name: a.nullable("PROGRAM_GROUP_NAME")?,
                paired_run: a.nullable("PAIRED_RUN")?,
                jump_size: a.nullable("JUMP_SIZE")?,
                add_pg: a.get("ADD_PG_TAG_TO_READS")?,
                clip_adapters: a.get("CLIP_ADAPTERS")?,
                bisulfite: a.get("IS_BISULFITE_SEQUENCE")?,
                aligned_only: a.get("ALIGNED_READS_ONLY")?,
                max_gaps: a.get("MAX_INSERTIONS_OR_DELETIONS")?,
                retain: a.list("ATTRIBUTES_TO_RETAIN")?,
                remove: a.list("ATTRIBUTES_TO_REMOVE")?,
                reverse: a.list("ATTRIBUTES_TO_REVERSE")?,
                revcomp: a.list("ATTRIBUTES_TO_REVERSE_COMPLEMENT")?,
                read1_trim: a.get("READ1_TRIM")?,
                read2_trim: a.get("READ2_TRIM")?,
                orientations: a.constants("EXPECTED_ORIENTATIONS", PairOrientation::valueOf)?,
                keep_proper: a.get("ALIGNER_PROPER_PAIR_FLAGS")?,
                sort_order: a
                    .constant("SORT_ORDER", SortOrder::valueOf)?
                    .unwrap_or(SortOrder::coordinate),
                strategy: a.get_constant(
                    "PRIMARY_ALIGNMENT_STRATEGY",
                    PrimaryAlignmentStrategy::new,
                    PrimaryAlignmentStrategy::new("BestMapq")?,
                )?,
                clip_overlap: a.get("CLIP_OVERLAPPING_READS")?,
                hard_clip: a.get("HARD_CLIP_OVERLAPPING_READS")?,
                include_secondary: a.get("INCLUDE_SECONDARY_ALIGNMENTS")?,
                mate_cigar: a.nullable("ADD_MATE_CIGAR")?.unwrap_or_default(),
                unmap_contaminant: a.get("UNMAP_CONTAMINANT_READS")?,
                min_unclipped: a.get("MIN_UNCLIPPED_BASES")?,
                matching_tags: a.list("MATCHING_DICTIONARY_TAGS")?,
                unmapping: a.constant("UNMAPPED_READ_STRATEGY", |name| match name {
                    "DO_NOT_CHANGE" => Ok(Unmap::DO_NOT_CHANGE),
                    "DO_NOT_CHANGE_INVALID" => Ok(Unmap::DO_NOT_CHANGE_INVALID),
                    "COPY_TO_TAG" => Ok(Unmap::COPY_TO_TAG),
                    "MOVE_TO_TAG" => Ok(Unmap::MOVE_TO_TAG),
                    _ => Err("UnmappingReadStrategy"),
                })?,
            };
            validated(
                job,
                |job| Ok(job.customCommandLineValidation()),
                move |mut job, state| {
                    a.require("MAX_RECORDS_IN_RAM")?;
                    job.io = late_alignment_io(state);
                    job.io.reference = reference_file(state)?;
                    job.mate_cigar = a.get("ADD_MATE_CIGAR")?;
                    job.doWork()
                },
            )
        }
        "FastqToSam" => {
            let job = FastqToSam {
                fastq: a.get("FASTQ")?,
                mate: a.nullable("FASTQ2")?,
                output: a.get("OUTPUT")?,
                sequential: a.get("USE_SEQUENTIAL_FASTQS")?,
                quality: a.constant("QUALITY_FORMAT", FastqToSam::parse_quality)?,
                rg: a.nullable("READ_GROUP_NAME")?,
                sample: a.nullable("SAMPLE_NAME")?,
                library: a.nullable("LIBRARY_NAME")?,
                platform: a.nullable("PLATFORM")?,
                unit: a.nullable("PLATFORM_UNIT")?,
                center: a.nullable("SEQUENCING_CENTER")?,
                insert: a.nullable("PREDICTED_INSERT_SIZE")?,
                description: a.nullable("DESCRIPTION")?,
                date: a.constant("RUN_DATE", FastqToSam::parse_date)?,
                model: a.nullable("PLATFORM_MODEL")?,
                program: a.nullable("PROGRAM_GROUP")?,
                comments: a.texts("COMMENT")?,
                order: a.get_constant(
                    "SORT_ORDER",
                    FastqToSam::parse_order,
                    FastqToSam::parse_order("unsorted")?,
                )?,
                min: a.get("MIN_Q")?,
                max: a.get("MAX_Q")?,
                skip: a.late("ALLOW_AND_IGNORE_EMPTY_LINES"),
                allow_empty: a.late("ALLOW_EMPTY_FASTQ"),
            };
            validated(
                job,
                move |job| {
                    a.dereference(
                        "FASTQ",
                        r#"Cannot invoke "htsjdk.io.IOPath.isPath()" because "ioPath" is null"#,
                    )?;
                    job.customCommandLineValidation()
                },
                |mut job, state| job.doWork(&writer_io(state)),
            )
        }
        TO_FASTQ | TO_TAGS => {
            let mut job = SamToFastq {
                FASTQ: a.nullable("FASTQ")?,
                SECOND_END_FASTQ: a.nullable("SECOND_END_FASTQ")?,
                UNPAIRED_FASTQ: a.nullable("UNPAIRED_FASTQ")?,
                OUTPUT_PER_RG: a.get("OUTPUT_PER_RG")?,
                COMPRESS_OUTPUTS_PER_RG: a.nullable("COMPRESS_OUTPUTS_PER_RG")?,
                RG_TAG: a.nullable("RG_TAG")?,
                OUTPUT_DIR: a.nullable("OUTPUT_DIR")?,
                RE_REVERSE: a.get("RE_REVERSE")?,
                INTERLEAVE: a.get("INTERLEAVE")?,
                INCLUDE_NON_PF_READS: a.get("INCLUDE_NON_PF_READS")?,
                CLIPPING_ATTRIBUTE: a.nullable("CLIPPING_ATTRIBUTE")?,
                CLIPPING_ACTION: a.nullable("CLIPPING_ACTION")?,
                CLIPPING_MIN_LENGTH: a.get("CLIPPING_MIN_LENGTH")?,
                READ1_TRIM: a.get("READ1_TRIM")?,
                READ2_TRIM: a.get("READ2_TRIM")?,
                READ1_MAX_BASES_TO_WRITE: a.nullable("READ1_MAX_BASES_TO_WRITE")?,
                READ2_MAX_BASES_TO_WRITE: a.nullable("READ2_MAX_BASES_TO_WRITE")?,
                QUALITY: a.nullable("QUALITY")?,
                INCLUDE_NON_PRIMARY_ALIGNMENTS: a.get("INCLUDE_NON_PRIMARY_ALIGNMENTS")?,
                tags: None,
            };
            if tool == TO_TAGS {
                job.tags = Some(SamToFastqWithTags::new(
                    a.texts("SEQUENCE_TAG_GROUP")?,
                    a.texts("QUALITY_TAG_GROUP")?,
                    a.texts("TAG_GROUP_SEPERATOR")?,
                    a.nullable("COMPRESS_OUTPUTS_PER_TAG_GROUP")?,
                ));
            }
            validated(
                job,
                |job| {
                    // The subclass goes on to the validation of SamToFastq.
                    let tags = job.tags.as_ref();
                    let errors = tags.and_then(|tags| tags.customCommandLineValidation());
                    Ok(errors.or_else(|| job.customCommandLineValidation()))
                },
                move |mut job, state| job.doWork(a.get("INPUT")?, &alignment_io(state)?),
            )
        }
        TILE_SAMPLE => validated(
            (),
            move |()| {
                a.require("FRACTION")?;
                let fraction = a.get("FRACTION")?;
                Ok(
                    PositionBasedDownsampleSam::new(fraction, program("", false))
                        .customCommandLineValidation(),
                )
            },
            move |(), state| {
                let line = state.getCommandLine().unwrap_or_default();
                let program = NativeCommandLine {
                    name: tool,
                    command: line,
                    legacy: state.is_legacy(),
                };
                let mut job = PositionBasedDownsampleSam::new(a.get("FRACTION")?, program);
                job.REMOVE_DUPLICATE_INFORMATION = a.get("REMOVE_DUPLICATE_INFORMATION")?;
                job.ALLOW_MULTIPLE_DOWNSAMPLING_DESPITE_WARNINGS =
                    a.get("ALLOW_MULTIPLE_DOWNSAMPLING_DESPITE_WARNINGS")?;
                job.STOP_AFTER = a.nullable("STOP_AFTER")?;
                job.READ_NAME_REGEX = a.nullable("READ_NAME_REGEX")?;
                let io = late_alignment_io(state);
                job.doWork(a.get("INPUT")?, a.get("OUTPUT")?, &io)
            },
        ),
        "DownsampleSam" => validated(
            (),
            move |()| Ok(downsample(a, program("", false))?.customCommandLineValidation()),
            move |(), state| {
                let line = state.getCommandLine().unwrap_or_default();
                let mut job = downsample(
                    a,
                    NativeCommandLine {
                        name: tool,
                        command: line,
                        legacy: state.is_legacy(),
                    },
                )?;
                job.started = state.started.ok_or("Not started")?;
                job.doWork(a.get("INPUT")?, a.get("OUTPUT")?, &alignment_io(state)?)?;
                Ok(0)
            },
        ),
        "MergeSamFiles" => {
            let job = MergeSamFiles {
                sort_order: a.late("SORT_ORDER"),
                assume_sorted: a.get("ASSUME_SORTED")?,
                merge_sequence_dictionaries: a.get("MERGE_SEQUENCE_DICTIONARIES")?,
                use_threading: a.get("USE_THREADING")?,
                comments: a.texts("COMMENT")?,
                intervals: a.nullable("INTERVALS")?,
            };
            validated(
                job,
                move |job| {
                    let order = a.constant("SORT_ORDER", FastqToSam::parse_order)?;
                    Ok(job.customCommandLineValidation(a.get("CREATE_INDEX")?, order))
                },
                move |job, state| {
                    let io = alignment_io(state)?;
                    job.doWork(a.texts("INPUT")?, a.get("OUTPUT")?, &state.TMP_DIR, &io)?;
                    Ok(0)
                },
            )
        }
        "SplitSamByNumberOfReads" => {
            let split = SplitOptions {
                files: a.get("SPLIT_TO_N_FILES")?,
                reads: a.get("SPLIT_TO_N_READS")?,
                total: a.get("TOTAL_READS_IN_INPUT")?,
                prefix: a.concatenated("OUT_PREFIX")?,
            };
            validated(
                split,
                |split| Ok(SplitSamByNumberOfReads::customCommandLineValidation(*split)),
                move |split, state| {
                    let (input, output) = (a.get("INPUT")?, a.get("OUTPUT")?);
                    SplitSamByNumberOfReads::doWork(input, output, split, &alignment_io(state)?)
                },
            )
        }
        "ViewSam" => validated(
            (),
            move |()| {
                let (header, records) = (a.get("HEADER_ONLY")?, a.get("RECORDS_ONLY")?);
                Ok(ViewSam::customCommandLineValidation(header, records))
            },
            move |(), state| run(tool, a, state),
        ),
        "AddOrReplaceReadGroups" => {
            let mut tags = BTreeMap::new();
            for name in [
                "RGID",
                "RGLB",
                "RGPL",
                "RGPU",
                "RGSM",
                "RGCN",
                "RGDS",
                "RGDT",
                "RGKS",
                "RGFO",
                "RGPG",
                "RGPI",
                "RGPM",
                "SORT_ORDER",
            ] {
                if let Some(value) = a.text(name)? {
                    tags.insert(name.to_owned(), value);
                }
            }
            validated(
                tags,
                |tags| {
                    let errors = AddOrReplaceReadGroups::customCommandLineValidation(tags);
                    Ok((!errors.is_empty()).then_some(errors))
                },
                move |tags, state| {
                    let (input, path) = (a.get("INPUT")?, a.path("INPUT")?);
                    let (output, io) = (a.get("OUTPUT")?, alignment_io(state)?);
                    AddOrReplaceReadGroups::doWork(input, &path, output, &tags, &io)?;
                    Ok(0)
                },
            )
        }
        _ => command(move |state| run(tool, a, state)),
    })
}

use std::collections::BTreeMap;

/// The program record before the command line is known.
fn program(command: &str, legacy: bool) -> NativeCommandLine<'_> {
    NativeCommandLine {
        name: "",
        command,
        legacy,
    }
}
fn downsample<'a>(a: Values, program: NativeCommandLine<'a>) -> NativeResult<DownsampleSam<'a>> {
    Ok(DownsampleSam {
        strategy: a.late("STRATEGY"),
        probability: a.get("PROBABILITY")?,
        accuracy: a.get("ACCURACY")?,
        seed: a.nullable("RANDOM_SEED")?,
        metrics: a.late_nullable("METRICS_FILE"),
        started: std::time::UNIX_EPOCH,
        program,
    })
}

/// The commands without their own validation.
fn run(tool: &str, a: Values, state: &CommandLineProgram) -> NativeResult<i32> {
    match tool {
        "CompareSAMs" => {
            policy(state)?;
            let command = CompareSAMs {
                SAM_FILES: Some(
                    a.texts("SAM_FILES")?
                        .iter()
                        .map(|s| Some(CompareSAMs::file(s)))
                        .collect(),
                ),
                OUTPUT: a.nullable("OUTPUT")?.map(CompareSAMs::file),
                // The CLI resolves PicardHtsPath to a File before doWork.
                // Direct callers may supply a relative File instead.
                REFERENCE_SEQUENCE: state.REFERENCE_SEQUENCE.clone(),
                samComparisonArgumentCollection: Some(SAMComparisonArgumentCollection {
                    LENIENT_HEADER: a.get("LENIENT_HEADER")?,
                    LENIENT_DUP: a.get("LENIENT_DUP")?,
                    LENIENT_LOW_MQ_ALIGNMENT: a.get("LENIENT_LOW_MQ_ALIGNMENT")?,
                    LENIENT_UNKNOWN_MQ_ALIGNMENT: a.get("LENIENT_UNKNOWN_MQ_ALIGNMENT")?,
                    LOW_MQ_THRESHOLD: a.get("LOW_MQ_THRESHOLD")?,
                    COMPARE_MQ: a.get("COMPARE_MQ")?,
                }),
                headers: state.getMetricsFile(),
            };
            return command.doWork().map_err(Into::into);
        }
        "CheckTerminatorBlock" => return run_check(a.get("INPUT")?),
        "BuildBamIndex" => BuildBamIndex::doWork(
            a.get("INPUT")?,
            a.nullable("OUTPUT")?,
            a.nullable("REFERENCE_SEQUENCE")?,
            policy(state)?,
        )?,
        "CalculateReadGroupChecksum" => {
            policy(state)?;
            CalculateReadGroupChecksum::doWork(
                a.get("INPUT")?,
                a.nullable("OUTPUT")?,
                a.nullable("REFERENCE_SEQUENCE")?,
            )?
        }
        "AddCommentsToBam" => AddCommentsToBam::doWork(
            a.get("INPUT")?,
            a.get("OUTPUT")?,
            a.texts("COMMENT")?,
            a.nullable("REFERENCE_SEQUENCE")?,
            policy(state)?,
            state.CREATE_MD5_FILE,
            a.get("CREATE_INDEX")?,
        )?,
        "FixMateInformation" => {
            let job = FixMateInformation {
                assume_sorted: a.get("ASSUME_SORTED")?,
                add_mate_cigar: a.get("ADD_MATE_CIGAR")?,
                ignore_missing_mates: a.get("IGNORE_MISSING_MATES")?,
            };
            return job.doWork(
                a.texts("INPUT")?,
                a.nullable("OUTPUT")?,
                a.nullable("SORT_ORDER")?,
                &alignment_io(state)?,
            );
        }
        "RevertOriginalBaseQualitiesAndAddMateCigar" => {
            let mut job = RevertOriginalBaseQualitiesAndAddMateCigar::new(
                alignment_io(state)?,
                a.nullable("CREATE_INDEX")?,
                Some(state.CREATE_MD5_FILE),
            );
            job.restore = a.get("RESTORE_ORIGINAL_QUALITIES")?;
            job.limit = a.get("MAX_RECORDS_TO_EXAMINE")?;
            job.doWork(a.get("INPUT")?, a.get("OUTPUT")?, a.nullable("SORT_ORDER")?)?;
        }
        "SplitSamByLibrary" => {
            return SplitSamByLibrary::doWork(
                a.get("INPUT")?,
                a.get("OUTPUT")?,
                &alignment_io(state)?,
            );
        }
        "ViewSam" => {
            // A null equals none of the constants, so that nothing is filtered.
            let status = |field| -> NativeResult<&str> { Ok(a.nullable(field)?.unwrap_or("All")) };
            let selection = Selection {
                header_only: a.get("HEADER_ONLY")?,
                records_only: a.get("RECORDS_ONLY")?,
                unmapped: Selection::status(status("ALIGNMENT_STATUS")?, "Aligned", "Unaligned")?,
                failed: Selection::status(status("PF_STATUS")?, "PF", "NonPF")?,
                intervals: a.nullable("INTERVAL_LIST")?,
            };
            return ViewSam::doWork(a.get("INPUT")?, &selection, &alignment_io(state)?);
        }
        "ReorderSam" => {
            let job = ReorderSam {
                allow_incomplete_dict_concordance: a.get("ALLOW_INCOMPLETE_DICT_CONCORDANCE")?,
                allow_contig_length_discordance: a.get("ALLOW_CONTIG_LENGTH_DISCORDANCE")?,
            };
            return job.doWork(
                a.get("INPUT")?,
                a.get("SEQUENCE_DICTIONARY")?,
                a.get("OUTPUT")?,
                &alignment_io(state)?,
            );
        }
        "GatherBamFiles" => {
            // Copying blocks and reading CRAM take a null stringency.
            GatherBamFiles::doWork(
                a.texts("INPUT")?,
                a.get("OUTPUT")?,
                &late_alignment_io(state),
            )?
        }
        "ReplaceSamHeader" => ReplaceSamHeader::doWork(
            a.get("INPUT")?,
            a.get("HEADER")?,
            a.get("OUTPUT")?,
            &alignment_io(state)?,
        )?,
        "AddOATag" => {
            return AddOATag::doWork(
                &a.path("INPUT")?,
                &a.path("OUTPUT")?,
                a.nullable("INTERVAL_LIST")?,
                &alignment_io(state)?,
            );
        }
        "SetNmMdAndUqTags" | "SetNmAndUqTags" => {
            let fix = if tool == "SetNmAndUqTags" {
                SetNmAndUqTags::doWork
            } else {
                SetNmMdAndUqTags::doWork
            };
            fix(
                a.get("INPUT")?,
                a.get("OUTPUT")?,
                &alignment_io(state)?,
                a.get("IS_BISULFITE_SEQUENCE")?,
                a.get("SET_ONLY_UQ")?,
            )?;
        }
        "CleanSam" => CleanSam::doWork(a.get("INPUT")?, a.get("OUTPUT")?, &alignment_io(state)?)?,
        "SortSam" => SortSam::doWork(
            a.get("INPUT")?,
            a.get("OUTPUT")?,
            SortOrder::new(a.get("SORT_ORDER")?)?,
            &alignment_io(state)?,
        )?,
        "SamFormatConverter" => {
            SamFormatConverter::doWork(a.get("INPUT")?, a.get("OUTPUT")?, &alignment_io(state)?)?
        }
        "BamIndexStats" => BamIndexStats::doWork(a.get("INPUT")?)?,
        _ => return Err(format!("Unsupported standalone command {tool}").into()),
    }
    Ok(0)
}

fn run_check(path: &str) -> NativeResult<i32> {
    let (status, code) = CheckTerminatorBlock::doWork(path)?;
    err_println!("{status}");
    Ok(code)
}
