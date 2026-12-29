//! Commands of the Java package `picard.fingerprint`: from the parsed arguments to the command's Rust type.

use crate::cli::command::{Command, Values, command, reference_file, validated};
use rupicard_core::picard::cmdline::command_line_program::{
    CommandLineProgram, MetricsFile, NativeResult,
};

use rupicard_core::picard::fingerprint::{
    crosscheck_fingerprints::ValidationStringency, crosscheck_metric::DataType,
};

fn data_type(name: &str) -> Result<DataType, &'static str> {
    let mut types = DataType::values().into_iter();
    types.find(|t| t.name() == name).ok_or("DataType")
}

/// What FingerprintChecker does with a stringency: it fails with STRICT only and keeps
/// quiet with SILENT only. The reader of a SAM header refuses a null by itself.
fn checker_policy(state: &CommandLineProgram) -> ValidationStringency {
    let policy = state.VALIDATION_STRINGENCY;
    policy.unwrap_or(ValidationStringency::LENIENT)
}

/// Binds the arguments of a command of this package.
pub(in crate::cli) fn bind(tool: &'static str, a: Values) -> NativeResult<Box<dyn Command>> {
    Ok(match tool {
        "CheckFingerprint" => {
            use rupicard_core::picard::fingerprint::check_fingerprint::CheckFingerprint;
            let check = CheckFingerprint {
                input: a.get("INPUT")?,
                genotypes: a.get("GENOTYPES")?,
                haplotype_map: a.get("HAPLOTYPE_MAP")?,
                output: a.nullable("OUTPUT")?,
                summary_output: a.nullable("SUMMARY_OUTPUT")?,
                detail_output: a.nullable("DETAIL_OUTPUT")?,
                reference_sequence: a.nullable("REFERENCE_SEQUENCE")?,
                observed_sample_alias: a.nullable("OBSERVED_SAMPLE_ALIAS")?,
                expected_sample_alias: a.nullable("EXPECTED_SAMPLE_ALIAS")?,
                genotype_lod_threshold: a.get("GENOTYPE_LOD_THRESHOLD")?,
                ignore_read_groups: a.get("IGNORE_READ_GROUPS")?,
                exit_code_when_expected_sample_not_found: a
                    .get("EXIT_CODE_WHEN_EXPECTED_SAMPLE_NOT_FOUND")?,
                exit_code_when_no_valid_checks: a.get("EXIT_CODE_WHEN_NO_VALID_CHECKS")?,
                headers: MetricsFile::new(),
            };
            validated(
                check,
                move |check| {
                    a.dereference(
                        "INPUT",
                        r#"Cannot invoke "String.length()" because "this.input" is null"#,
                    )?;
                    check.customCommandLineValidation()
                },
                |mut check, state| {
                    check.headers = state.getMetricsFile();
                    check.doWork()
                },
            )
        }
        "CrosscheckFingerprints" | "CrosscheckReadGroupFingerprints" => {
            use rupicard_core::picard::fingerprint::{
                crosscheck_fingerprints::CrosscheckFingerprints,
                crosscheck_read_group_fingerprints::CrosscheckReadGroupFingerprints,
                fingerprint::CrosscheckMode,
            };
            let mut base = CrosscheckFingerprints::default();
            base.INPUT = Some(a.list("INPUT")?);
            base.INPUT_INDEX_MAP = a.nullable("INPUT_INDEX_MAP")?;
            base.REQUIRE_INDEX_FILES = a.get("REQUIRE_INDEX_FILES")?;
            base.INPUT_SAMPLE_MAP = a.nullable("INPUT_SAMPLE_MAP")?;
            base.INPUT_SAMPLE_FILE_MAP = a.nullable("INPUT_SAMPLE_FILE_MAP")?;
            base.SECOND_INPUT = Some(a.list("SECOND_INPUT")?);
            base.SECOND_INPUT_INDEX_MAP = a.nullable("SECOND_INPUT_INDEX_MAP")?;
            base.SECOND_INPUT_SAMPLE_MAP = a.nullable("SECOND_INPUT_SAMPLE_MAP")?;
            base.SAMPLE_INDIVIDUAL_MAP = a.nullable("SAMPLE_INDIVIDUAL_MAP")?;
            base.CROSSCHECK_MODE = a.constant("CROSSCHECK_MODE", |mode| match mode {
                "CHECK_SAME_SAMPLE" => Ok(CrosscheckMode::CheckSameSample),
                "CHECK_ALL_OTHERS" => Ok(CrosscheckMode::CheckAllOthers),
                _ => Err("CrosscheckMode"),
            })?;
            base.OUTPUT = a.nullable("OUTPUT")?;
            base.MATRIX_OUTPUT = a.nullable("MATRIX_OUTPUT")?;
            base.HAPLOTYPE_MAP = a.get("HAPLOTYPE_MAP")?;
            base.LOD_THRESHOLD = a.get("LOD_THRESHOLD")?;
            base.CROSSCHECK_BY = a.constant("CROSSCHECK_BY", data_type)?;
            base.NUM_THREADS = a.get("NUM_THREADS")?;
            base.CALCULATE_TUMOR_AWARE_RESULTS = a.get("CALCULATE_TUMOR_AWARE_RESULTS")?;
            base.ALLOW_DUPLICATE_READS = a.get("ALLOW_DUPLICATE_READS")?;
            base.GENOTYPING_ERROR_RATE = a.get("GENOTYPING_ERROR_RATE")?;
            base.OUTPUT_ERRORS_ONLY = a.get("OUTPUT_ERRORS_ONLY")?;
            base.LOSS_OF_HET_RATE = a.get("LOSS_OF_HET_RATE")?;
            base.EXPECT_ALL_GROUPS_TO_MATCH = a.get("EXPECT_ALL_GROUPS_TO_MATCH")?;
            base.EXIT_CODE_WHEN_MISMATCH = a.get("EXIT_CODE_WHEN_MISMATCH")?;
            base.EXIT_CODE_WHEN_NO_VALID_CHECKS = a.get("EXIT_CODE_WHEN_NO_VALID_CHECKS")?;
            base.MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK =
                a.get("MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK")?;
            base.TEST_INPUT_READABILITY = a.get("TEST_INPUT_READABILITY")?;
            base.REFERENCE_SEQUENCE = a.nullable("REFERENCE_SEQUENCE")?;
            if tool == "CrosscheckReadGroupFingerprints" {
                let sub = CrosscheckReadGroupFingerprints {
                    base,
                    CROSSCHECK_SAMPLES: a.get("CROSSCHECK_SAMPLES")?,
                    CROSSCHECK_LIBRARIES: a.get("CROSSCHECK_LIBRARIES")?,
                    EXPECT_ALL_READ_GROUPS_TO_MATCH: a.get("EXPECT_ALL_READ_GROUPS_TO_MATCH")?,
                };
                validated(
                    sub,
                    |job| job.customCommandLineValidation(),
                    |mut job, state| {
                        job.base.VALIDATION_STRINGENCY = checker_policy(state);
                        job.base.headers = state.getMetricsFile();
                        job.doWork()
                    },
                )
            } else {
                validated(
                    base,
                    |job| job.customCommandLineValidation(),
                    |mut job, state| {
                        job.VALIDATION_STRINGENCY = checker_policy(state);
                        job.headers = state.getMetricsFile();
                        job.doWork()
                    },
                )
            }
        }
        _ => command(move |state| run(tool, a, state)),
    })
}

/// The commands without their own validation.
fn run(tool: &str, a: Values, state: &CommandLineProgram) -> NativeResult<i32> {
    match tool {
        "ConvertHaplotypeDatabaseToVcf" => {
            use rupicard_core::picard::fingerprint::convert_haplotype_database_to_vcf::ConvertHaplotypeDatabaseToVcf;
            return ConvertHaplotypeDatabaseToVcf.doWork(
                a.get("INPUT")?,
                a.get("OUTPUT")?,
                a.get("REFERENCE_SEQUENCE")?,
            );
        }
        "LiftOverHaplotypeMap" => {
            use rupicard_core::picard::fingerprint::lift_over_haplotype_map::LiftOverHaplotypeMap;
            return LiftOverHaplotypeMap.doWork(
                a.get("INPUT")?,
                a.get("OUTPUT")?,
                a.get("SEQUENCE_DICTIONARY")?,
                a.get("CHAIN")?,
            );
        }
        "ClusterCrosscheckMetrics" => {
            use rupicard_core::picard::fingerprint::cluster_crosscheck_metrics::ClusterCrosscheckMetrics;
            let mut job = ClusterCrosscheckMetrics {
                INPUT: a.get("INPUT")?,
                OUTPUT: a.nullable("OUTPUT")?,
                LOD_THRESHOLD: a.get("LOD_THRESHOLD")?,
                headers: state.getMetricsFile(),
            };
            job.doWork()
        }
        "IdentifyContaminant" | "ExtractFingerprint" => {
            use rupicard_core::picard::fingerprint::{
                extract_fingerprint::ExtractFingerprint, identify_contaminant::IdentifyContaminant,
            };
            let input = a.get("INPUT")?;
            let output = a.get("OUTPUT")?;
            let haplotype_map = a.get("HAPLOTYPE_MAP")?;
            let contamination = a.get("CONTAMINATION")?;
            let sample_alias = a.nullable("SAMPLE_ALIAS")?;
            let verbosity = a.get("VERBOSITY")?;
            let test_input_readability = a.get("TEST_INPUT_READABILITY")?;
            let reference_file = &|| reference_file(state);
            if tool == "IdentifyContaminant" {
                let identify = IdentifyContaminant {
                    input,
                    output,
                    haplotype_map,
                    contamination,
                    sample_alias,
                    verbosity,
                    test_input_readability,
                    reference_file,
                    validation_stringency: checker_policy(state),
                    locus_max_reads: a.get("LOCUS_MAX_READS")?,
                    extract_contaminated: a.get("EXTRACT_CONTAMINATED")?,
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
                reference_file,
                validation_stringency: checker_policy(state),
                locus_max_reads: a.get("LOCUS_MAX_READS")?,
                extract_contamination: a.get("EXTRACT_CONTAMINATION")?,
                reader_has_reference: true,
                extract_non_representatives_too: a.get("EXTRACT_NON_REPRESENTATIVES_TOO")?,
            };
            extract.doWork()
        }
        "CalculateFingerprintMetrics" => {
            use rupicard_core::picard::fingerprint::calculate_fingerprint_metrics::CalculateFingerprintMetrics;
            let tool = CalculateFingerprintMetrics {
                input: a.texts("INPUT")?,
                output: a.get("OUTPUT")?,
                haplotype_map: a.get("HAPLOTYPE_MAP")?,
                calculate_by: a.constant("CALCULATE_BY", data_type)?,
                test_input_readability: a.get("TEST_INPUT_READABILITY")?,
                headers: state.getMetricsFile(),
            };
            tool.doWork()
        }
        _ => Err(format!("Unsupported standalone command {tool}").into()),
    }
}
