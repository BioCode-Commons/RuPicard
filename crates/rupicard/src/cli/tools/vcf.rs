//! Commands of the Java package `picard.vcf`: from the parsed arguments to the command's Rust type.

use crate::cli::command::{Command, Values, command, validated};
use rupicard_core::picard::cmdline::command_line_program::{CommandLineProgram, NativeResult};
use rupicard_core::picard::vcf::accumulate_variant_calling_metrics::AccumulateVariantCallingMetrics;
use rupicard_core::picard::vcf::collect_variant_calling_metrics::CollectVariantCallingMetrics;
use rupicard_core::picard::vcf::fix_vcf_header::FixVcfHeader;
use rupicard_core::picard::vcf::gather_vcfs::GatherVcfs;
use rupicard_core::picard::vcf::genotype_concordance::GenotypeConcordance;
use rupicard_core::picard::vcf::liftover_vcf::LiftoverVcf;
use rupicard_core::picard::vcf::make_sites_only_vcf::MakeSitesOnlyVcf;
use rupicard_core::picard::vcf::make_vcf_sample_name_map::MakeVcfSampleNameMap;
use rupicard_core::picard::vcf::mendelian_violations::find_mendelian_violations::FindMendelianViolations;
use rupicard_core::picard::vcf::merge_vcfs::MergeVcfs;
use rupicard_core::picard::vcf::rename_sample_in_vcf::RenameSampleInVcf;
use rupicard_core::picard::vcf::sort_vcf::SortVcf;
use rupicard_core::picard::vcf::split_vcfs::SplitVcfs;
use rupicard_core::picard::vcf::update_vcf_sequence_dictionary::UpdateVcfSequenceDictionary;
use rupicard_core::picard::vcf::vcf_format_converter::VcfFormatConverter;
use rupicard_core::picard::vcf::vcf_to_interval_list::VcfToIntervalList;

/// The reference with which a command opens SEQUENCE_DICTIONARY. Without a dictionary the command
/// does not look at it, so that it may be one that no file system provider knows.
fn dictionary_reference(a: Values) -> NativeResult<Option<String>> {
    match a.nullable::<&str>("SEQUENCE_DICTIONARY")? {
        Some(_) => a.nullable("REFERENCE_SEQUENCE"),
        None => Ok(None),
    }
}

/// Binds the arguments of a command of this package.
pub(in crate::cli) fn bind(tool: &'static str, a: Values) -> NativeResult<Box<dyn Command>> {
    Ok(match tool {
        "FixVcfHeader" => validated(
            (),
            move |()| {
                Ok(FixVcfHeader::customCommandLineValidation(
                    a.nullable("HEADER")?,
                    a.get("CHECK_FIRST_N_RECORDS")?,
                ))
            },
            move |(), _| {
                FixVcfHeader::doWork(
                    a.get("INPUT")?,
                    a.get("OUTPUT")?,
                    a.nullable("HEADER")?,
                    a.get("CHECK_FIRST_N_RECORDS")?,
                    a.get("ENFORCE_SAME_SAMPLES")?,
                )
            },
        ),
        "GenotypeConcordance" => {
            let job = GenotypeConcordance {
                truth_vcf: a.get("TRUTH_VCF")?,
                call_vcf: a.get("CALL_VCF")?,
                truth_sample: a.nullable("TRUTH_SAMPLE")?,
                call_sample: a.nullable("CALL_SAMPLE")?,
                output: a.concatenated("OUTPUT")?,
                output_vcf: a.get("OUTPUT_VCF")?,
                intervals: a.texts("INTERVALS")?,
                intersect_intervals: a.get("INTERSECT_INTERVALS")?,
                min_gq: a.get("MIN_GQ")?,
                min_dp: a.get("MIN_DP")?,
                output_all_rows: a.get("OUTPUT_ALL_ROWS")?,
                use_vcf_index: a.get("USE_VCF_INDEX")?,
                missing_sites_hom_ref: a.get("MISSING_SITES_HOM_REF")?,
                ignore_filter_status: a.get("IGNORE_FILTER_STATUS")?,
                headers: Default::default(),
                snp_counter: Default::default(),
                indel_counter: Default::default(),
            };
            validated(
                job,
                move |job| {
                    a.dereference(
                        "TRUTH_VCF",
                        r#"Cannot invoke "picard.nio.PicardHtsPath.toPath()" because "this.TRUTH_VCF" is null"#,
                    )?;
                    job.customCommandLineValidation()
                },
                |mut job, state| {
                    job.headers = state.getMetricsFile();
                    job.doWork()
                },
            )
        }
        "FindMendelianViolations" => {
            let male = a.list::<String>("MALE_CHROMS")?;
            let female = a.list::<String>("FEMALE_CHROMS")?;
            validated(
                (),
                move |()| {
                    Ok(FindMendelianViolations::customCommandLineValidation(
                        &male, &female,
                    ))
                },
                move |(), state| run(tool, a, state),
            )
        }
        _ => command(move |state| run(tool, a, state)),
    })
}

/// The commands without their own validation.
fn run(tool: &str, a: Values, state: &CommandLineProgram) -> NativeResult<i32> {
    match tool {
        "CollectVariantCallingMetrics" => {
            return CollectVariantCallingMetrics {
                input: a.get("INPUT")?,
                output: a.get("OUTPUT")?,
                dbsnp: a.get("DBSNP")?,
                target_intervals: a.nullable("TARGET_INTERVALS")?,
                sequence_dictionary: a.nullable("SEQUENCE_DICTIONARY")?,
                gvcf_input: a.get("GVCF_INPUT")?,
                thread_count: a.get("THREAD_COUNT")?,
                headers: state.getMetricsFile(),
            }
            .doWork();
        }
        "AccumulateVariantCallingMetrics" => {
            return AccumulateVariantCallingMetrics {
                input: a.texts("INPUT")?,
                output: a.get("OUTPUT")?,
                headers: state.getMetricsFile(),
            }
            .doWork();
        }
        "LiftoverVcf" => {
            return LiftoverVcf {
                input: a.get("INPUT")?,
                output: a.get("OUTPUT")?,
                reference: a.get("REFERENCE_SEQUENCE")?,
                chain: a.get("CHAIN")?,
                reject: a.get("REJECT")?,
                warn_on_missing_contig: a.get("WARN_ON_MISSING_CONTIG")?,
                log_failed_intervals: a.get("LOG_FAILED_INTERVALS")?,
                write_original_position: a.get("WRITE_ORIGINAL_POSITION")?,
                write_original_alleles: a.get("WRITE_ORIGINAL_ALLELES")?,
                min_match: a.get("LIFTOVER_MIN_MATCH")?,
                allow_missing_fields: a.get("ALLOW_MISSING_FIELDS_IN_HEADER")?,
                recover_swapped: a.get("RECOVER_SWAPPED_REF_ALT")?,
                tags_to_reverse: a.list("TAGS_TO_REVERSE")?,
                tags_to_drop: a.list("TAGS_TO_DROP")?,
                disable_sort: a.get("DISABLE_SORT")?,
                create_index: a.get("CREATE_INDEX")?,
                max_records_in_ram: a.nullable("MAX_RECORDS_IN_RAM")?,
                tmp_dirs: a.texts("TMP_DIR")?,
            }
            .doWork();
        }
        "FindMendelianViolations" => {
            return FindMendelianViolations {
                input: a.get("INPUT")?,
                output: a.get("OUTPUT")?,
                trios: a.get("TRIOS")?,
                vcf_dir: a.nullable("VCF_DIR")?,
                min_gq: a.get("MIN_GQ")?,
                min_dp: a.get("MIN_DP")?,
                min_het_fraction: a.get("MIN_HET_FRACTION")?,
                skip: a.list("SKIP_CHROMS")?,
                male: a.list("MALE_CHROMS")?,
                female: a.list("FEMALE_CHROMS")?,
                par: a.list("PSEUDO_AUTOSOMAL_REGIONS")?,
                thread_count: a.get("THREAD_COUNT")?,
                tab_mode: a.get("TAB_MODE")?,
                headers: state.getMetricsFile(),
            }
            .doWork();
        }
        "FilterVcf" => {
            use rupicard_core::picard::vcf::filter::filter_vcf::FilterVcf;
            let mut job = FilterVcf::new();
            job.create_index = a.get("CREATE_INDEX")?;
            job.min_gq = a.get("MIN_GQ")?;
            job.min_dp = a.get("MIN_DP")?;
            job.min_ab = a.get("MIN_AB")?;
            job.min_qd = a.get("MIN_QD")?;
            job.max_fs = a.get("MAX_FS")?;
            return job.doWork(
                a.get("INPUT")?,
                a.get("OUTPUT")?,
                a.nullable("JAVASCRIPT_FILE")?,
            );
        }
        "GatherVcfs" => {
            let mut job = GatherVcfs::new();
            job.create_index = a.get("CREATE_INDEX")?;
            return job.doWork(
                a.texts("INPUT"),
                a.get("OUTPUT")?,
                a.texts("COMMENT")?,
                a.get("REORDER_INPUT_BY_FIRST_VARIANT")?,
            );
        }
        "MergeVcfs" => {
            let mut job = MergeVcfs::new();
            job.create_index = a.get("CREATE_INDEX")?;
            job.reference_sequence = dictionary_reference(a)?;
            return job.doWork(
                a.texts("INPUT")?,
                a.get("OUTPUT")?,
                a.nullable("SEQUENCE_DICTIONARY")?,
                a.texts("COMMENT")?,
            );
        }
        "SortVcf" => {
            let mut job = SortVcf::new();
            job.create_index = a.get("CREATE_INDEX")?;
            job.reference_sequence = dictionary_reference(a)?;
            return job.doWork(
                a.texts("INPUT")?,
                a.get("OUTPUT")?,
                a.nullable("SEQUENCE_DICTIONARY")?,
                a.get("MAX_RECORDS_IN_RAM")?,
                a.texts("TMP_DIR")?,
            );
        }
        "VcfFormatConverter" => {
            let mut job = VcfFormatConverter::new();
            job.create_index = a.get("CREATE_INDEX")?;
            return job.doWork(a.get("INPUT")?, a.get("OUTPUT")?, a.get("REQUIRE_INDEX")?);
        }
        "UpdateVcfSequenceDictionary" => {
            return UpdateVcfSequenceDictionary::doWork(
                a.get("INPUT")?,
                a.get("OUTPUT")?,
                a.get("SEQUENCE_DICTIONARY")?,
                a.get("CREATE_INDEX")?,
            );
        }
        "RenameSampleInVcf" => {
            return RenameSampleInVcf::doWork(
                a.get("INPUT")?,
                a.get("OUTPUT")?,
                a.nullable("OLD_SAMPLE_NAME")?,
                a.late("NEW_SAMPLE_NAME"),
                a.get("CREATE_INDEX")?,
            );
        }
        "SplitVcfs" => {
            let mut job = SplitVcfs::new();
            job.create_index = a.get("CREATE_INDEX")?;
            job.reference_sequence = dictionary_reference(a)?;
            return job.doWork(
                a.get("INPUT")?,
                a.get("SNP_OUTPUT")?,
                a.get("INDEL_OUTPUT"),
                a.nullable("SEQUENCE_DICTIONARY")?,
                a.late("STRICT"),
            );
        }
        "MakeSitesOnlyVcf" => {
            let mut job = MakeSitesOnlyVcf::new();
            job.create_index = a.get("CREATE_INDEX")?;
            return job.doWork(
                a.get("INPUT")?,
                a.get("OUTPUT")?,
                a.texts("SAMPLE")?.iter().map(String::as_str).collect(),
            );
        }
        "MakeVcfSampleNameMap" => {
            return MakeVcfSampleNameMap::doWork(
                a.texts("INPUT")?.iter().map(String::as_str).collect(),
                a.get("OUTPUT")?,
            );
        }
        "VcfToIntervalList" => {
            return VcfToIntervalList::doWork(
                a.get("INPUT")?,
                a.get("OUTPUT")?,
                a.get("INCLUDE_FILTERED")?,
                a.concatenated("VARIANT_ID_METHOD")?,
            );
        }
        _ => Err(format!("Unsupported standalone command {tool}").into()),
    }
}
