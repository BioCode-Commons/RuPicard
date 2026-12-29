//! Commands of the Java package `picard.arrays`: from the parsed arguments to the command's Rust type.

use crate::cli::command::{Command, Values, command, validated};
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
use rupicard_core::picard::cmdline::command_line_program::{CommandLineProgram, NativeResult};

/// Binds the arguments of a command of this package.
pub(in crate::cli) fn bind(tool: &'static str, a: Values) -> NativeResult<Box<dyn Command>> {
    Ok(match tool {
        "GtcToVcf" => {
            let job = GtcToVcf {
                input: a.get("INPUT")?,
                output: a.get("OUTPUT")?,
                reference: a.get("REFERENCE_SEQUENCE")?,
                manifest: a.get("EXTENDED_ILLUMINA_MANIFEST")?,
                cluster: a.get("CLUSTER_FILE")?,
                bpm: a.get("ILLUMINA_BEAD_POOL_MANIFEST_FILE")?,
                sample_alias: a.concatenated("SAMPLE_ALIAS")?,
                expected_gender: a.nullable("EXPECTED_GENDER")?,
                pipeline_version: a.nullable("PIPELINE_VERSION")?,
                analysis_version_number: a.nullable("ANALYSIS_VERSION_NUMBER")?,
                gender_gtc: a.nullable("GENDER_GTC")?,
                fingerprint_vcf: a.nullable("FINGERPRINT_GENOTYPES_VCF_FILE")?,
                strict: a.get("DO_NOT_ALLOW_CALLS_ON_ZEROED_OUT_ASSAYS")?,
                max_records: a.get("MAX_RECORDS_IN_RAM")?,
                tmp_dirs: a.texts("TMP_DIR")?,
                picard_version: "",
                dictionary: None,
            };
            validated(
                job,
                move |job| {
                    a.require("INPUT")?;
                    job.customCommandLineValidation()
                },
                |mut job, state| {
                    job.picard_version = state.getVersion();
                    job.doWork()
                },
            )
        }
        "CreateExtendedIlluminaManifest" => {
            let job = CreateExtendedIlluminaManifest {
                input: a.get("INPUT")?,
                output: a.get("OUTPUT")?,
                report: a.get("REPORT_FILE")?,
                reference: CreateExtendedIlluminaManifest::makeReferenceArgumentCollection(
                    a.get("REFERENCE_SEQUENCE")?,
                ),
                bad: a.nullable("BAD_ASSAYS_FILE")?,
                cluster: a.nullable("CLUSTER_FILE")?,
                db: a.nullable("DBSNP_FILE")?,
                duplicates: a.get("FLAG_DUPLICATES")?,
                target: a.get("TARGET_BUILD")?,
                builds: a.texts("SUPPORTED_BUILD")?,
                references: a.texts("SUPPORTED_REFERENCE_FILE")?,
                chains: a.texts("SUPPORTED_CHAIN_FILE")?,
            };
            validated(
                job,
                move |job| {
                    a.require("INPUT")?;
                    job.customCommandLineValidation()
                },
                |job, _| job.doWork(),
            )
        }
        "CollectArraysVariantCallingMetrics" => {
            let job = CollectArraysVariantCallingMetrics {
                input: a.get("INPUT")?,
                output: a.get("OUTPUT")?,
                dbsnp: a.get("DBSNP")?,
                sequence_dictionary: a.nullable("SEQUENCE_DICTIONARY")?,
                num_processors: a.get("NUM_PROCESSORS")?,
                call_rate_pf_threshold: a.get("CALL_RATE_PF_THRESHOLD")?,
                headers: Default::default(),
            };
            validated(
                job,
                move |job| {
                    a.dereference(
                        "CALL_RATE_PF_THRESHOLD",
                        r#"Cannot invoke "java.lang.Double.doubleValue()" because "picard.arrays.CollectArraysVariantCallingMetrics.CALL_RATE_PF_THRESHOLD" is null"#,
                    )?;
                    Ok(job.customCommandLineValidation())
                },
                |mut job, state| {
                    job.headers = state.getMetricsFile();
                    job.doWork()
                },
            )
        }
        _ => command(move |state| run(tool, a, state)),
    })
}

/// The commands without their own validation.
fn run(tool: &str, a: Values, state: &CommandLineProgram) -> NativeResult<i32> {
    match tool {
        "CreateBafRegressMetricsFile" => {
            return CreateBafRegressMetricsFile::doWork(
                a.get("INPUT")?,
                a.concatenated("OUTPUT")?,
                &state.getMetricsFile(),
            );
        }
        "CreateVerifyIDIntensityContaminationMetricsFile" => {
            return CreateVerifyIDIntensityContaminationMetricsFile::doWork(
                a.get("INPUT")?,
                a.concatenated("OUTPUT")?,
                &state.getMetricsFile(),
            );
        }
        "CombineGenotypingArrayVcfs" => {
            return CombineGenotypingArrayVcfs::new().doWork(
                a.texts("INPUT")?,
                a.get("OUTPUT")?,
                a.get("CREATE_INDEX")?,
            );
        }
        "CompareGtcFiles" => {
            let inputs = a.texts("INPUT")?;
            return CompareGtcFiles::default().doWork(
                inputs,
                a.get("ILLUMINA_BEAD_POOL_MANIFEST_FILE")?,
                a.get("VERBOSITY")?,
            );
        }
        "BpmToNormalizationManifestCsv" => {
            return BpmToNormalizationManifestCsv::doWork(
                a.get("INPUT")?,
                a.get("CLUSTER_FILE")?,
                a.get("OUTPUT")?,
            );
        }
        "MergePedIntoVcf" => {
            return MergePedIntoVcf::doWork(
                a.nullable("ORIGINAL_VCF")?,
                a.get("PED_FILE")?,
                a.get("MAP_FILE")?,
                a.get("ZCALL_THRESHOLDS_FILE")?,
                a.concatenated("ZCALL_VERSION")?,
                a.get("OUTPUT")?,
            );
        }
        "VcfToAdpc" => {
            return VcfToAdpc::doWork(
                a.texts("VCF")?,
                a.get("OUTPUT")?,
                a.get("SAMPLES_FILE")?,
                a.get("NUM_MARKERS_FILE")?,
            );
        }
        _ => Err(format!("Unsupported standalone command {tool}").into()),
    }
}
