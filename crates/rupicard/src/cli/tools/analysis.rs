//! Commands of the Java package `picard.analysis`: from the parsed arguments to the command's Rust type.

use crate::cli::command::{Command, Values, alignment_io, command, policy, validated};
use rupicard_core::picard::analysis::collect_alignment_summary_metrics::CollectAlignmentSummaryMetrics;
use rupicard_core::picard::analysis::collect_base_distribution_by_cycle::CollectBaseDistributionByCycle;
use rupicard_core::picard::analysis::collect_gc_bias_metrics::CollectGcBiasMetrics;
use rupicard_core::picard::analysis::collect_insert_size_metrics::CollectInsertSizeMetrics;
use rupicard_core::picard::analysis::collect_jumping_library_metrics::CollectJumpingLibraryMetrics;
use rupicard_core::picard::analysis::collect_quality_yield_metrics::CollectQualityYieldMetrics;
use rupicard_core::picard::analysis::collect_quality_yield_metrics_flow::CollectQualityYieldMetricsFlow;
use rupicard_core::picard::analysis::collect_quality_yield_metrics_snvq::CollectQualityYieldMetricsSNVQ;
use rupicard_core::picard::analysis::collect_raw_wgs_metrics::CollectRawWgsMetrics;
use rupicard_core::picard::analysis::collect_rna_seq_metrics::CollectRnaSeqMetrics;
use rupicard_core::picard::analysis::collect_rrbs_metrics::CollectRrbsMetrics;
use rupicard_core::picard::analysis::collect_umi_prevalence_metrics::CollectUmiPrevalenceMetrics;
use rupicard_core::picard::analysis::collect_wgs_metrics::CollectWgsMetrics;
use rupicard_core::picard::analysis::collect_wgs_metrics_with_non_zero_coverage::CollectWgsMetricsWithNonZeroCoverage;
use rupicard_core::picard::analysis::compare_metrics::CompareMetrics;
use rupicard_core::picard::analysis::directed::collect_hs_metrics::CollectHsMetrics;
use rupicard_core::picard::analysis::directed::collect_targeted_metrics::{
    CollectTargetedMetrics, PanelOptions,
};
use rupicard_core::picard::analysis::directed::collect_targeted_pcr_metrics::CollectTargetedPcrMetrics;
use rupicard_core::picard::analysis::directed::rna_seq_metrics_collector::StrandSpecificity;
use rupicard_core::picard::analysis::mean_quality_by_cycle::MeanQualityByCycle;
use rupicard_core::picard::analysis::metric_accumulation_level::MetricAccumulationLevel;
use rupicard_core::picard::analysis::quality_score_distribution::QualityScoreDistribution;
use rupicard_core::picard::analysis::single_pass_sam_program::{CycleOutput, SinglePassSamProgram};
use rupicard_core::picard::cmdline::command_line_program::{
    CommandLineProgram, MetricsFile, NativeResult,
};
use rupicard_core::picard::flow::flow_based_argument_collection::FlowBasedArgumentCollection;

use rupicard_core::picard::analysis::artifacts::collect_sequencing_artifact_metrics::{
    ArtifactOptions, CollectSequencingArtifactMetrics,
};
use rupicard_core::picard::analysis::artifacts::convert_sequencing_artifact_to_oxo_g::ConvertSequencingArtifactToOxoG;
use rupicard_core::picard::analysis::collect_multiple_metrics::{
    CollectMultipleMetrics, Program as Multiple,
};
use rupicard_core::picard::analysis::collect_oxo_g_metrics::CollectOxoGMetrics;

/// Binds the arguments of a command of this package.
pub(in crate::cli) fn bind(tool: &'static str, a: Values) -> NativeResult<Box<dyn Command>> {
    Ok(match tool {
        "CollectInsertSizeMetrics" => validated(
            (),
            move |()| {
                collect_insert_size_metrics(a, MetricsFile::new)?.customCommandLineValidation()
            },
            move |(), state| {
                scan(a, state)?.doWork(&mut collect_insert_size_metrics(a, || {
                    state.getMetricsFile()
                })?)?;
                Ok(0)
            },
        ),
        "CollectAlignmentSummaryMetrics" => validated(
            (),
            move |()| {
                collect_alignment_summary_metrics(a, MetricsFile::new)?
                    .customCommandLineValidation()
            },
            move |(), state| {
                scan(a, state)?.doWork(&mut collect_alignment_summary_metrics(a, || {
                    state.getMetricsFile()
                })?)?;
                Ok(0)
            },
        ),
        "CollectGcBiasMetrics" => validated(
            (),
            move |()| collect_gc_bias_metrics(a, MetricsFile::new)?.customCommandLineValidation(),
            move |(), state| {
                scan(a, state)?
                    .doWork(&mut collect_gc_bias_metrics(a, || state.getMetricsFile())?)?;
                Ok(0)
            },
        ),
        "CollectRnaSeqMetrics" => validated(
            (),
            move |()| collect_rna_seq_metrics(a, MetricsFile::new)?.customCommandLineValidation(),
            move |(), state| {
                scan(a, state)?
                    .doWork(&mut collect_rna_seq_metrics(a, || state.getMetricsFile())?)?;
                Ok(0)
            },
        ),
        "CollectRrbsMetrics" => validated(
            (),
            move |()| collect_rrbs_metrics(a, MetricsFile::new)?.customCommandLineValidation(),
            move |(), state| {
                collect_rrbs_metrics(a, || state.getMetricsFile())?.doWork()?;
                Ok(0)
            },
        ),
        "CollectOxoGMetrics" => validated(
            (),
            move |()| Ok(collect_oxog_metrics(a, MetricsFile::new)?.customCommandLineValidation()),
            move |(), state| collect_oxog_metrics(a, || state.getMetricsFile())?.doWork(),
        ),
        "CollectBaseDistributionByCycle" => validated(
            (),
            move |()| {
                CollectBaseDistributionByCycle::new(cycle_output(a, MetricsFile::new)?)
                    .customCommandLineValidation()
            },
            move |(), state| {
                let output = cycle_output(a, || state.getMetricsFile())?;
                scan(a, state)?.doWork(&mut CollectBaseDistributionByCycle::new(output))?;
                Ok(0)
            },
        ),
        "MeanQualityByCycle" => validated(
            (),
            move |()| {
                MeanQualityByCycle::new(cycle_output(a, MetricsFile::new)?)
                    .customCommandLineValidation()
            },
            move |(), state| {
                let output = cycle_output(a, || state.getMetricsFile())?;
                scan(a, state)?.doWork(&mut MeanQualityByCycle::new(output))?;
                Ok(0)
            },
        ),
        "QualityScoreDistribution" => validated(
            (),
            move |()| {
                QualityScoreDistribution::new(
                    cycle_output(a, MetricsFile::new)?,
                    a.get("INCLUDE_NO_CALLS")?,
                )
                .customCommandLineValidation()
            },
            move |(), state| {
                let output = cycle_output(a, || state.getMetricsFile())?;
                scan(a, state)?.doWork(&mut QualityScoreDistribution::new(
                    output,
                    a.get("INCLUDE_NO_CALLS")?,
                ))?;
                Ok(0)
            },
        ),
        "CollectSequencingArtifactMetrics" => validated(
            (),
            move |()| {
                let intervals = std::sync::OnceLock::new();
                let options = artifact_options(a)?;
                let job =
                    CollectSequencingArtifactMetrics::new(options, MetricsFile::new(), &intervals);
                Ok(job.customCommandLineValidation())
            },
            move |(), state| {
                let intervals = std::sync::OnceLock::new();
                let options = artifact_options(a)?;
                let headers = state.getMetricsFile();
                scan(a, state)?.doWork(&mut CollectSequencingArtifactMetrics::new(
                    options, headers, &intervals,
                ))?;
                Ok(0)
            },
        ),
        "ConvertSequencingArtifactToOxoG" => validated(
            ConvertSequencingArtifactToOxoG {
                input_base: a.nullable("INPUT_BASE")?,
                pre_adapter_in: a.nullable("PRE_ADAPTER_IN")?,
                bait_bias_in: a.nullable("BAIT_BIAS_IN")?,
                output_base: a.nullable("OUTPUT_BASE")?,
                oxog_out: a.nullable("OXOG_OUT")?,
                headers: MetricsFile::new(),
            },
            |job| Ok(job.customCommandLineValidation()),
            |mut job, state| {
                job.headers = state.getMetricsFile();
                job.doWork()
            },
        ),
        "CompareMetrics" => validated(
            CompareMetrics {
                INPUT: Some(
                    a.texts("INPUT")?
                        .iter()
                        .map(|s| CompareMetrics::file(s))
                        .collect(),
                ),
                OUTPUT: a.nullable("OUTPUT")?.map(CompareMetrics::file),
                OUTPUT_TABLE: a.nullable("OUTPUT_TABLE")?.map(CompareMetrics::file),
                METRICS_TO_IGNORE: Some(a.list("METRICS_TO_IGNORE")?),
                METRICS_NOT_REQUIRED: Some(a.list("METRICS_NOT_REQUIRED")?),
                METRIC_ALLOWABLE_RELATIVE_CHANGE: Some(a.list("METRIC_ALLOWABLE_RELATIVE_CHANGE")?),
                IGNORE_HISTOGRAM_DIFFERENCES: a.get("IGNORE_HISTOGRAM_DIFFERENCES")?,
                KEY: Some(a.list("KEY")?),
                ..Default::default()
            },
            |command| Ok(command.customCommandLineValidation()?),
            move |mut command, state| {
                command.headers = state.getMetricsFile();
                Ok(command.doWork()?)
            },
        ),
        "CollectMultipleMetrics" => {
            let mut job = CollectMultipleMetrics::default();
            job.INPUT = a.get("INPUT")?;
            job.OUTPUT = a.nullable("OUTPUT")?;
            job.REFERENCE_SEQUENCE = a.nullable("REFERENCE_SEQUENCE")?;
            job.ASSUME_SORTED = a.get("ASSUME_SORTED")?;
            job.STOP_AFTER = a.get("STOP_AFTER")?;
            job.FILE_EXTENSION = a.nullable("FILE_EXTENSION")?;
            job.INTERVALS = a.nullable("INTERVALS")?;
            job.DB_SNP = a.nullable("DB_SNP")?;
            job.REF_FLAT = a.nullable("REF_FLAT")?;
            job.INCLUDE_UNPAIRED = a.get("INCLUDE_UNPAIRED")?;
            job.DO_NOT_CREATE_PLOTS = a.get("DO_NOT_CREATE_PLOTS")?;
            job.IGNORE_SEQUENCE = a.list("IGNORE_SEQUENCE")?;
            job.EXTRA_ARGUMENT = Some(a.list("EXTRA_ARGUMENT")?);
            job.PROGRAM = a.constants("PROGRAM", Multiple::valueOf)?;
            job.METRIC_ACCUMULATION_LEVEL = a.constants(
                "METRIC_ACCUMULATION_LEVEL",
                MetricAccumulationLevel::valueOf,
            )?;
            validated(
                job,
                |job| job.customCommandLineValidation(),
                |mut job, state| {
                    job.use_legacy_parser = state.is_legacy();
                    job.io.policy = policy(state)?.to_owned();
                    job.headers = state.getMetricsFile();
                    job.doWork()
                },
            )
        }
        "CollectWgsMetricsWithNonZeroCoverage" => validated(
            (),
            move |()| {
                let job = CollectWgsMetricsWithNonZeroCoverage::from_policy(
                    wgs_metrics(tool, a)?,
                    a.nullable("CHART_OUTPUT")?,
                );
                job.customCommandLineValidation()
            },
            move |(), state| {
                policy(state)?;
                CollectWgsMetricsWithNonZeroCoverage::from_policy(
                    wgs_metrics(tool, a)?,
                    a.nullable("CHART_OUTPUT")?,
                )
                .doWork(
                    state.getCommandLine().unwrap_or_default(),
                    state.started.ok_or("Not started")?,
                )
            },
        ),
        "CollectHsMetrics" | "CollectTargetedPcrMetrics" => {
            let hs = tool == "CollectHsMetrics";
            validated(
                (),
                move |()| Ok(targeted_metrics(hs, a)?.customCommandLineValidation()),
                move |(), state| {
                    targeted_metrics(hs, a)?.doWork(
                        state.getCommandLine().unwrap_or_default(),
                        state.started.ok_or("Not started")?,
                    )
                },
            )
        }
        _ => command(move |state| run(tool, a, state)),
    })
}

/// The arguments declared by SinglePassSamProgram.
fn scan(a: Values, state: &CommandLineProgram) -> NativeResult<SinglePassSamProgram<'static>> {
    Ok(SinglePassSamProgram {
        input: a.get("INPUT")?,
        io: alignment_io(state)?,
        assume_sorted: a.get("ASSUME_SORTED")?,
        stop_after: a.get("STOP_AFTER")?,
    })
}
fn collect_insert_size_metrics(
    a: Values,
    headers: impl Fn() -> MetricsFile<i32>,
) -> NativeResult<CollectInsertSizeMetrics<'static>> {
    Ok(CollectInsertSizeMetrics {
        INPUT: a.nullable("INPUT")?,
        OUTPUT: a.nullable("OUTPUT")?,
        Histogram_FILE: a.nullable("Histogram_FILE")?,
        DEVIATIONS: a.get("DEVIATIONS")?,
        HISTOGRAM_WIDTH: a.nullable("HISTOGRAM_WIDTH")?,
        MIN_HISTOGRAM_WIDTH: a.nullable("MIN_HISTOGRAM_WIDTH")?,
        MINIMUM_PCT: a.get("MINIMUM_PCT")?,
        METRIC_ACCUMULATION_LEVEL: a.constants(
            "METRIC_ACCUMULATION_LEVEL",
            MetricAccumulationLevel::valueOf,
        )?,
        INCLUDE_DUPLICATES: a.get("INCLUDE_DUPLICATES")?,
        multiCollector: None,
        headers: headers(),
    })
}
fn collect_alignment_summary_metrics(
    a: Values,
    headers: impl Fn() -> MetricsFile<i32>,
) -> NativeResult<CollectAlignmentSummaryMetrics<'static>> {
    Ok(CollectAlignmentSummaryMetrics{
                INPUT:a.nullable("INPUT")?,
                REFERENCE_SEQUENCE:a.nullable("REFERENCE_SEQUENCE")?,
                OUTPUT:a.nullable("OUTPUT")?,
                HISTOGRAM_FILE:a.nullable("HISTOGRAM_FILE")?,
                MAX_INSERT_SIZE:a.get("MAX_INSERT_SIZE")?,
                EXPECTED_PAIR_ORIENTATIONS:a.constants("EXPECTED_PAIR_ORIENTATIONS", rupicard_core::picard::analysis::collect_alignment_summary_metrics::PairOrientation::valueOf)?.into_iter().collect(),
                ADAPTER_SEQUENCE:a.texts("ADAPTER_SEQUENCE")?,
                METRIC_ACCUMULATION_LEVEL:a.texts("METRIC_ACCUMULATION_LEVEL")?.iter().map(|v| MetricAccumulationLevel::valueOf(v)).collect::<Result<Vec<_>,_>>()?,
                IS_BISULFITE_SEQUENCED:a.get("IS_BISULFITE_SEQUENCED")?,
                COLLECT_ALIGNMENT_INFORMATION:a.get("COLLECT_ALIGNMENT_INFORMATION")?,
                collector:None,headers:headers(),
            })
}
fn collect_gc_bias_metrics(
    a: Values,
    headers: impl Fn() -> MetricsFile<i32>,
) -> NativeResult<CollectGcBiasMetrics<'static>> {
    Ok(CollectGcBiasMetrics {
        OUTPUT: a.nullable("OUTPUT")?,
        CHART_OUTPUT: a.nullable("CHART_OUTPUT")?,
        SUMMARY_OUTPUT: a.nullable("SUMMARY_OUTPUT")?,
        REFERENCE_SEQUENCE: a.nullable("REFERENCE_SEQUENCE")?,
        SCAN_WINDOW_SIZE: a.get("SCAN_WINDOW_SIZE")?,
        MINIMUM_GENOME_FRACTION: a.get("MINIMUM_GENOME_FRACTION")?,
        METRIC_ACCUMULATION_LEVEL: a.constants(
            "METRIC_ACCUMULATION_LEVEL",
            MetricAccumulationLevel::valueOf,
        )?,
        IS_BISULFITE_SEQUENCED: a.get("IS_BISULFITE_SEQUENCED")?,
        ALSO_IGNORE_DUPLICATES: a.get("ALSO_IGNORE_DUPLICATES")?,
        multiCollector: None,
        reference: None,
        details: headers(),
        summary: headers(),
    })
}
fn collect_rna_seq_metrics(
    a: Values,
    headers: impl Fn() -> MetricsFile<i32>,
) -> NativeResult<CollectRnaSeqMetrics<'static>> {
    Ok(CollectRnaSeqMetrics {
        INPUT: a.nullable("INPUT")?,
        OUTPUT: a.nullable("OUTPUT")?,
        REF_FLAT: a.nullable("REF_FLAT")?,
        RIBOSOMAL_INTERVALS: a.nullable("RIBOSOMAL_INTERVALS")?,
        STRAND_SPECIFICITY: a
            .constant("STRAND_SPECIFICITY", StrandSpecificity::valueOf)?
            // A null is not NONE and not the other strand either.
            .unwrap_or(StrandSpecificity::SECOND_READ_TRANSCRIPTION_STRAND),
        MINIMUM_LENGTH: a.get("MINIMUM_LENGTH")?,
        CHART_OUTPUT: a.nullable("CHART_OUTPUT")?,
        IGNORE_SEQUENCE: a.texts("IGNORE_SEQUENCE")?,
        RRNA_FRAGMENT_PERCENTAGE: a.get("RRNA_FRAGMENT_PERCENTAGE")?,
        METRIC_ACCUMULATION_LEVEL: a.constants(
            "METRIC_ACCUMULATION_LEVEL",
            MetricAccumulationLevel::valueOf,
        )?,
        END_BIAS_BASES: a.get("END_BIAS_BASES")?,
        collector: None,
        plotSubtitle: String::new(),
        file: headers(),
    })
}
fn collect_rrbs_metrics(
    a: Values,
    headers: impl Fn() -> MetricsFile<i32>,
) -> NativeResult<CollectRrbsMetrics<'static>> {
    Ok(CollectRrbsMetrics {
        INPUT: a.get("INPUT")?,
        METRICS_FILE_PREFIX: a.get("METRICS_FILE_PREFIX")?,
        REFERENCE_SEQUENCE: a.get("REFERENCE")?,
        MINIMUM_READ_LENGTH: a.get("MINIMUM_READ_LENGTH")?,
        C_QUALITY_THRESHOLD: a.get("C_QUALITY_THRESHOLD")?,
        NEXT_BASE_QUALITY_THRESHOLD: a.get("NEXT_BASE_QUALITY_THRESHOLD")?,
        MAX_MISMATCH_RATE: a.get("MAX_MISMATCH_RATE")?,
        SEQUENCE_NAMES: a.texts("SEQUENCE_NAMES")?,
        ASSUME_SORTED: a.get("ASSUME_SORTED")?,
        METRIC_ACCUMULATION_LEVEL: a.constants(
            "METRIC_ACCUMULATION_LEVEL",
            MetricAccumulationLevel::valueOf,
        )?,
        DO_NOT_CREATE_PLOTS: a.get("DO_NOT_CREATE_PLOTS")?,
        policy: a.get("VALIDATION_STRINGENCY")?,
        details: headers(),
        summary: headers(),
    })
}
fn collect_oxog_metrics(
    a: Values,
    headers: impl Fn() -> MetricsFile<i32>,
) -> NativeResult<CollectOxoGMetrics<'static>> {
    Ok(CollectOxoGMetrics {
        input: a.get("INPUT")?,
        output: a.get("OUTPUT")?,
        reference: a.get("REFERENCE_SEQUENCE")?,
        policy: a.get("VALIDATION_STRINGENCY")?,
        intervals: a.nullable("INTERVALS")?,
        db_snp: a.nullable("DB_SNP")?,
        min_q: a.get("MINIMUM_QUALITY_SCORE")?,
        min_mq: a.get("MINIMUM_MAPPING_QUALITY")?,
        min_insert: a.get("MINIMUM_INSERT_SIZE")?,
        max_insert: a.get("MAXIMUM_INSERT_SIZE")?,
        include_non_pf: a.get("INCLUDE_NON_PF_READS")?,
        use_oq: a.get("USE_OQ")?,
        size: a.get("CONTEXT_SIZE")?,
        contexts: CollectOxoGMetrics::ordered_contexts(a.texts("CONTEXTS")?),
        stop_after: a.get("STOP_AFTER")?,
        headers: headers(),
    })
}
fn cycle_output(
    a: Values,
    headers: impl Fn() -> MetricsFile<i32>,
) -> NativeResult<CycleOutput<'static>> {
    Ok(CycleOutput {
        input: a.nullable("INPUT")?,
        output: a.nullable("OUTPUT")?,
        chart: a.nullable("CHART_OUTPUT")?,
        aligned_only: a.get("ALIGNED_READS_ONLY")?,
        pf_only: a.get("PF_READS_ONLY")?,
        headers: headers(),
    })
}
fn artifact_options(a: Values) -> NativeResult<ArtifactOptions<'static>> {
    Ok(ArtifactOptions {
        output: a.concatenated("OUTPUT")?,
        intervals: a.nullable("INTERVALS")?,
        db_snp: a.nullable("DB_SNP")?,
        min_quality: a.get("MINIMUM_QUALITY_SCORE")?,
        min_mapping: a.get("MINIMUM_MAPPING_QUALITY")?,
        min_insert: a.get("MINIMUM_INSERT_SIZE")?,
        max_insert: a.get("MAXIMUM_INSERT_SIZE")?,
        unpaired: a.get("INCLUDE_UNPAIRED")?,
        duplicates: a.get("INCLUDE_DUPLICATES")?,
        include_non_pf: a.get("INCLUDE_NON_PF_READS")?,
        tandem: a.get("TANDEM_READS")?,
        use_oq: a.get("USE_OQ")?,
        size: a.get("CONTEXT_SIZE")?,
        contexts: CollectSequencingArtifactMetrics::ordered_contexts(a.texts("CONTEXTS_TO_PRINT")?),
        extension: a.nullable("FILE_EXTENSION")?.unwrap_or_default(),
    })
}
fn wgs_metrics(tool: &str, a: Values) -> NativeResult<CollectWgsMetrics> {
    let initial = if tool == "CollectRawWgsMetrics" {
        CollectRawWgsMetrics::new().base
    } else {
        CollectWgsMetrics::default()
    };
    Ok(CollectWgsMetrics{
             INPUT:Some(a.get("INPUT")?),OUTPUT:Some(a.get("OUTPUT")?),REFERENCE_SEQUENCE:Some(a.get("REFERENCE_SEQUENCE")?),
             MINIMUM_MAPPING_QUALITY:a.get("MINIMUM_MAPPING_QUALITY")?,MINIMUM_BASE_QUALITY:a.get("MINIMUM_BASE_QUALITY")?,
             COVERAGE_CAP:a.get("COVERAGE_CAP")?,LOCUS_ACCUMULATION_CAP:a.get("LOCUS_ACCUMULATION_CAP")?,
             STOP_AFTER:a.get("STOP_AFTER")?,INCLUDE_BQ_HISTOGRAM:a.get("INCLUDE_BQ_HISTOGRAM")?,
             COUNT_UNPAIRED:a.get("COUNT_UNPAIRED")?,SAMPLE_SIZE:a.get("SAMPLE_SIZE")?,
             THEORETICAL_SENSITIVITY_OUTPUT:a.nullable("THEORETICAL_SENSITIVITY_OUTPUT")?,
             ALLELE_FRACTION: a.list("ALLELE_FRACTION")?,
             USE_FAST_ALGORITHM:a.get("USE_FAST_ALGORITHM")?,READ_LENGTH:a.get("READ_LENGTH")?,
             intervalArgumentCollection:rupicard_core::picard::analysis::collect_wgs_metrics::CollectWgsMetricsIntervalArgumentCollection{INTERVALS:a.nullable("INTERVALS")?},
             ..initial
         })
}
fn targeted_metrics(hs: bool, a: Values) -> NativeResult<Box<dyn CollectTargetedMetrics>> {
    let base = PanelOptions {
        INPUT: a.get("INPUT")?,
        OUTPUT: a.get("OUTPUT")?,
        REFERENCE_SEQUENCE: a.nullable("REFERENCE_SEQUENCE")?,
        TARGET_INTERVALS: a.list("TARGET_INTERVALS")?,
        METRIC_ACCUMULATION_LEVEL: a.constants(
            "METRIC_ACCUMULATION_LEVEL",
            MetricAccumulationLevel::valueOf,
        )?,
        PER_TARGET_COVERAGE: a.nullable("PER_TARGET_COVERAGE")?,
        PER_BASE_COVERAGE: a.nullable("PER_BASE_COVERAGE")?,
        NEAR_DISTANCE: a.get("NEAR_DISTANCE")?,
        MINIMUM_MAPPING_QUALITY: a.get("MINIMUM_MAPPING_QUALITY")?,
        MINIMUM_BASE_QUALITY: a.get("MINIMUM_BASE_QUALITY")?,
        CLIP_OVERLAPPING_READS: a.get("CLIP_OVERLAPPING_READS")?,
        INCLUDE_INDELS: a.get("INCLUDE_INDELS")?,
        COVERAGE_CAP: a.get("COVERAGE_CAP")?,
        SAMPLE_SIZE: a.get("SAMPLE_SIZE")?,
        THEORETICAL_SENSITIVITY_OUTPUT: a.nullable("THEORETICAL_SENSITIVITY_OUTPUT")?,
        ALLELE_FRACTION: a.list("ALLELE_FRACTION")?,
        policy: a.get("VALIDATION_STRINGENCY")?,
    };
    Ok(if hs {
        Box::new(CollectHsMetrics {
            base,
            BAIT_INTERVALS: a.list("BAIT_INTERVALS")?,
            BAIT_SET_NAME: a.nullable("BAIT_SET_NAME")?,
        })
    } else {
        Box::new(CollectTargetedPcrMetrics {
            base,
            AMPLICON_INTERVALS: a.get("AMPLICON_INTERVALS")?,
            CUSTOM_AMPLICON_SET_NAME: a.nullable("CUSTOM_AMPLICON_SET_NAME")?,
        })
    })
}
/// The commands without their own validation.
fn run(tool: &str, a: Values, state: &CommandLineProgram) -> NativeResult<i32> {
    match tool {
        "CollectWgsMetrics" | "CollectRawWgsMetrics" => {
            policy(state)?;
            return wgs_metrics(tool, a)?.doWork(
                state.getCommandLine().unwrap_or_default(),
                state.started.ok_or("Not started")?,
            );
        }
        "CollectJumpingLibraryMetrics" => {
            let mut collector = CollectJumpingLibraryMetrics {
                inputs: a.texts("INPUT")?,
                output: a.get("OUTPUT")?,
                minimum_mapping_quality: a.get("MINIMUM_MAPPING_QUALITY")?,
                tail_limit: a.get("TAIL_LIMIT")?,
                chimera_kb_min: a.get("CHIMERA_KB_MIN")?,
                io: alignment_io(state)?,
                headers: state.getMetricsFile(),
            };
            collector.doWork()?;
        }
        "CollectUmiPrevalenceMetrics" => {
            let mut collector = CollectUmiPrevalenceMetrics {
                input: a.get("INPUT")?,
                output: a.get("OUTPUT")?,
                barcode_tag: a.late("BARCODE_TAG"),
                barcode_bq: a.late("BARCODE_BQ"),
                minimum_mq: a.late("MINIMUM_MQ"),
                minimum_barcode_bq: a.nullable("MINIMUM_BARCODE_BQ")?,
                filter_unpaired: a.get("FILTER_UNPAIRED_READS")?,
                progress_interval: a.get("PROGRESS_STEP_INTERVAL")?,
                io: alignment_io(state)?,
                file: state.getMetricsFile(),
            };
            collector.doWork()?;
        }
        "CollectQualityYieldMetrics" => {
            let scan = scan(a, state)?;
            let mut collector = CollectQualityYieldMetrics {
                output: a.nullable("OUTPUT")?,
                headers: state.getMetricsFile(),
                original: a.get("USE_ORIGINAL_QUALITIES")?,
                secondary: a.get("INCLUDE_SECONDARY_ALIGNMENTS")?,
                supplementary: a.get("INCLUDE_SUPPLEMENTAL_ALIGNMENTS")?,
                flow: a.get("FLOW_MODE")?,
                collector: None,
            };
            scan.doWork(&mut collector)?;
        }
        "CollectQualityYieldMetricsSNVQ" => {
            let scan = scan(a, state)?;
            let mut collector = CollectQualityYieldMetricsSNVQ {
                output: a.get("OUTPUT")?,
                headers: state.getMetricsFile(),
                alternate: a.nullable("ALTERNATE_QUALITY_ATTRIBUTE")?,
                secondary: a.get("INCLUDE_SECONDARY_ALIGNMENTS")?,
                supplementary: a.get("INCLUDE_SUPPLEMENTAL_ALIGNMENTS")?,
                histogram: a.get("INCLUDE_BQ_HISTOGRAM")?,
                collector: None,
            };
            scan.doWork(&mut collector)?;
        }
        "CollectQualityYieldMetricsFlow" => {
            let scan = scan(a, state)?;
            let mut collector = CollectQualityYieldMetricsFlow {
                output: a.get("OUTPUT")?,
                headers: state.getMetricsFile(),
                args: FlowBasedArgumentCollection {
                    ignore_t0_tag: a.get("ignoreT0Tag")?,
                    filling_value: a.get("fillingValue")?,
                },
                secondary: a.get("INCLUDE_SECONDARY_ALIGNMENTS")?,
                supplementary: a.get("INCLUDE_SUPPLEMENTAL_ALIGNMENTS")?,
                histogram: a.get("INCLUDE_BQ_HISTOGRAM")?,
                collector: None,
            };
            collector.run(&scan)?;
        }
        "CollectIndependentReplicateMetrics" => {
            use rupicard_core::picard::analysis::replicates::collect_independent_replicate_metrics::CollectIndependentReplicateMetrics;
            let mut job = CollectIndependentReplicateMetrics {
                input: a.get("INPUT")?,
                vcf: a.get("VCF")?,
                output: a.get("OUTPUT")?,
                matrix: a.nullable("MATRIX_OUTPUT")?,
                sample: a.nullable("SAMPLE")?,
                mq: a.late("MINIMUM_MQ"),
                gq: a.late("MINIMUM_GQ"),
                bq: a.late("MINIMUM_BQ"),
                barcode_bq: a.late("MINIMUM_BARCODE_BQ"),
                paired: a.get("FILTER_UNPAIRED_READS")?,
                step: a.get("PROGRESS_STEP_INTERVAL")?,
                stop: a.late("STOP_AFTER"),
                tag: a.late("BARCODE_TAG"),
                quality: a.late("BARCODE_BQ"),
                io: alignment_io(state)?,
                headers: state.getMetricsFile(),
            };
            return job.doWork();
        }
        _ => return Err(format!("Unsupported standalone command {tool}").into()),
    }
    Ok(0)
}
