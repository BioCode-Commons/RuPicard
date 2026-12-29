//! Commands of the Java package `picard.illumina`: from the parsed arguments to the command's Rust type.

use crate::cli::command::{Command, Values, alignment_io, command, policy, validated};
use crate::cli::commands::{
    ADAPTER_COMMAND, BASECALLS_TO_FASTQ, BASECALLS_TO_SAM, EXTRACT_COMMAND, HISEQ_COMMAND,
};
use rupicard_core::helpers::hts_records::AlignmentIo;
use rupicard_core::picard::cmdline::command_line_program::{
    CommandLineProgram, MetricsFile, NativeResult,
};
use rupicard_core::picard::illumina::check_illumina_directory::CheckIlluminaDirectory;
use rupicard_core::picard::illumina::cluster_data_to_sam_converter::PopulateBarcode;
use rupicard_core::picard::illumina::collect_illumina_basecalling_metrics::CollectIlluminaBasecallingMetrics;
use rupicard_core::picard::illumina::collect_illumina_lane_metrics::{
    CollectIlluminaLaneMetrics, validation_policy,
};
use rupicard_core::picard::illumina::distance_metric::DistanceMetric;
use rupicard_core::picard::illumina::extract_barcodes_program::ExtractBarcodesProgram;
use rupicard_core::picard::illumina::extract_illumina_barcodes::ExtractIlluminaBarcodes;
use rupicard_core::picard::illumina::illumina_basecalls_to_fastq::{
    IlluminaBasecallsToFastq, ReadNameFormat,
};
use rupicard_core::picard::illumina::illumina_basecalls_to_sam::IlluminaBasecallsToSam;
use rupicard_core::picard::illumina::mark_illumina_adapters::MarkIlluminaAdapters;
use rupicard_core::picard::illumina::parser::illumina_data_type::IlluminaDataType;
use rupicard_core::picard::illumina::parser::read_structure::ReadStructure;
use rupicard_core::picard::illumina::quality::collect_hi_seq_x_pf_fail_metrics::CollectHiSeqXPfFailMetrics;
use rupicard_core::picard::util::illumina_util::{IlluminaAdapterId, IlluminaAdapterPair};

/// Binds the arguments of a command of this package.
pub(in crate::cli) fn bind(tool: &'static str, a: Values) -> NativeResult<Box<dyn Command>> {
    Ok(match tool {
        EXTRACT_COMMAND => {
            let mut cmd = ExtractIlluminaBarcodes::new();
            cmd.BARCODE_FILE = a.nullable("BARCODE_FILE")?;
            cmd.BARCODE = a.list("BARCODE")?;
            cmd.NUM_PROCESSORS = a.get("NUM_PROCESSORS")?;
            cmd.OUTPUT_DIR = a.nullable("OUTPUT_DIR")?;
            barcode_arguments(&mut cmd.base, a)?;
            validated(
                cmd,
                |cmd| cmd.customCommandLineValidation(),
                |mut cmd, state| {
                    cmd.base.headers = state.getMetricsFile();
                    cmd.doWork()
                },
            )
        }
        BASECALLS_TO_SAM => validated(
            basecalls_to_sam(a)?,
            |cmd| cmd.customCommandLineValidation(),
            |mut cmd, state| {
                cmd.TMP_DIR = state.TMP_DIR.clone();
                cmd.REFERENCE_SEQUENCE = state.REFERENCE_SEQUENCE.clone();
                cmd.base.headers = state.getMetricsFile();
                cmd.doWork()
            },
        ),
        BASECALLS_TO_FASTQ => validated(
            basecalls_to_fastq(a)?,
            |cmd| cmd.customCommandLineValidation(),
            |mut cmd, state| {
                cmd.TMP_DIR = state.TMP_DIR.clone();
                cmd.COMPRESSION_LEVEL = state.COMPRESSION_LEVEL;
                cmd.args.headers = state.getMetricsFile();
                cmd.doWork()
            },
        ),
        "CheckIlluminaDirectory" => {
            let types = a.texts("DATA_TYPES")?;
            let cmd = CheckIlluminaDirectory {
                BASECALLS_DIR: a.get("BASECALLS_DIR")?,
                READ_STRUCTURE: a.get("READ_STRUCTURE")?,
                LANES: a.list("LANES")?,
                TILE_NUMBERS: a.list("TILE_NUMBERS")?,
                DATA_TYPES: IlluminaDataType::VALUES
                    .into_iter()
                    .filter(|v| types.iter().any(|s| s == v.name()))
                    .collect(),
                FAKE_FILES: a.nullable("FAKE_FILES")?,
                LINK_LOCS: a.nullable("LINK_LOCS")?,
            };
            validated(
                cmd,
                move |cmd| {
                    a.require("BASECALLS_DIR")?;
                    Ok(cmd.customCommandLineValidation()?)
                },
                |mut cmd, _| Ok(cmd.doWork()?),
            )
        }
        ADAPTER_COMMAND => {
            let command = MarkIlluminaAdapters {
                INPUT: a.get("INPUT")?,
                OUTPUT: a.nullable("OUTPUT")?,
                METRICS: a.get("METRICS")?,
                MIN_MATCH_BASES_SE: a.get("MIN_MATCH_BASES_SE")?,
                MIN_MATCH_BASES_PE: a.get("MIN_MATCH_BASES_PE")?,
                MAX_ERROR_RATE_SE: a.get("MAX_ERROR_RATE_SE")?,
                MAX_ERROR_RATE_PE: a.get("MAX_ERROR_RATE_PE")?,
                PAIRED_RUN: a.nullable("PAIRED_RUN")?,
                ADAPTERS: a.constants("ADAPTERS", adapter)?,
                FIVE_PRIME_ADAPTER: a.nullable("FIVE_PRIME_ADAPTER")?,
                THREE_PRIME_ADAPTER: a.nullable("THREE_PRIME_ADAPTER")?,
                ADAPTER_TRUNCATION_LENGTH: a.get("ADAPTER_TRUNCATION_LENGTH")?,
                PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN: a
                    .get("PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN")?,
                NUM_ADAPTERS_TO_KEEP: a.get("NUM_ADAPTERS_TO_KEEP")?,
                headers: MetricsFile::new(),
                io: AlignmentIo::default(),
            };
            validated(
                command,
                |command| Ok(command.customCommandLineValidation()),
                |mut command, state| {
                    command.io = alignment_io(state)?;
                    command.headers = state.getMetricsFile();
                    command.doWork()
                },
            )
        }
        HISEQ_COMMAND => {
            let mut command = CollectHiSeqXPfFailMetrics::default();
            command.BASECALLS_DIR = a.get("BASECALLS_DIR")?;
            command.OUTPUT = a.concatenated("OUTPUT")?.into();
            command.LANE = a.nullable("LANE")?;
            command.PROB_EXPLICIT_READS = a.get("PROB_EXPLICIT_READS")?;
            command.NUM_PROCESSORS = a.get("NUM_PROCESSORS")?;
            command.N_CYCLES = a.get("N_CYCLES")?;
            validated(
                command,
                |command| Ok(command.customCommandLineValidation()),
                |mut command, state| {
                    command.headers = state.getMetricsFile();
                    command.doWork()
                },
            )
        }
        _ => command(move |state| run(tool, a, state)),
    })
}

/// The commands without their own validation.
fn run(tool: &str, a: Values, state: &CommandLineProgram) -> NativeResult<i32> {
    match tool {
        "CollectIlluminaBasecallingMetrics" => {
            let mut job = CollectIlluminaBasecallingMetrics::new();
            job.basecalls_dir = a.nullable("BASECALLS_DIR")?;
            job.barcodes_dir = a.nullable("BARCODES_DIR")?;
            job.lane = a.nullable("LANE")?;
            job.input = a.nullable("INPUT")?;
            job.read_structure = a.nullable("READ_STRUCTURE")?;
            job.output = a.nullable("OUTPUT")?;
            job.headers = state.getMetricsFile();
            job.doWork()?;
        }
        "CollectIlluminaLaneMetrics" => {
            let mut job = CollectIlluminaLaneMetrics {
                RUN_DIRECTORY: a.concatenated("RUN_DIRECTORY")?.into(),
                OUTPUT_DIRECTORY: a.nullable::<&str>("OUTPUT_DIRECTORY")?.map(Into::into),
                OUTPUT_PREFIX: a.concatenated("OUTPUT_PREFIX")?.into(),
                FILE_EXTENSION: a.nullable("FILE_EXTENSION")?,
                READ_STRUCTURE: a
                    .nullable("READ_STRUCTURE")?
                    .map(|s: &str| ReadStructure::parse(Some(s)))
                    .transpose()?,
                VALIDATION_STRINGENCY: validation_policy(policy(state).unwrap_or("STRICT"))?,
                headers: state.getMetricsFile(),
            };
            return job.doWork();
        }
        _ => return Err(format!("Unsupported standalone command {tool}").into()),
    }
    Ok(0)
}

fn adapter(name: &str) -> Result<IlluminaAdapterId, &'static str> {
    let mut pairs = IlluminaAdapterPair::values().into_iter();
    pairs
        .find(|pair| pair.name() == name)
        .ok_or("IlluminaAdapterPair")
}

/// The arguments declared by ExtractBarcodesProgram.
fn barcode_arguments(base: &mut ExtractBarcodesProgram, a: Values) -> NativeResult<()> {
    base.DISTANCE_MODE = a.constant("DISTANCE_MODE", |name| {
        DistanceMetric::VALUES
            .into_iter()
            .find(|v| v.name() == name)
            .ok_or("DistanceMetric")
    })?;
    base.MAX_MISMATCHES = a.get("MAX_MISMATCHES")?;
    base.MIN_MISMATCH_DELTA = a.get("MIN_MISMATCH_DELTA")?;
    base.MAX_NO_CALLS = a.get("MAX_NO_CALLS")?;
    base.MINIMUM_BASE_QUALITY = a.get("MINIMUM_BASE_QUALITY")?;
    base.MINIMUM_QUALITY = a.get("MINIMUM_QUALITY")?;
    base.LANE = Some(a.list("LANE")?);
    base.READ_STRUCTURE = a.nullable("READ_STRUCTURE")?;
    base.COMPRESS_OUTPUTS = a.get("COMPRESS_OUTPUTS")?;
    base.BASECALLS_DIR = a.nullable("BASECALLS_DIR")?;
    base.METRICS_FILE = a.nullable("METRICS_FILE")?;
    base.INPUT_PARAMS_FILE = a.nullable("INPUT_PARAMS_FILE")?;
    Ok(())
}

fn basecalls_to_sam(a: Values) -> NativeResult<IlluminaBasecallsToSam> {
    let mut cmd = IlluminaBasecallsToSam::default();
    cmd.BARCODES_DIR = a.nullable("BARCODES_DIR")?;
    cmd.OUTPUT = a.nullable("OUTPUT")?;
    cmd.RUN_BARCODE = a.nullable("RUN_BARCODE")?;
    cmd.SAMPLE_ALIAS = a.nullable("SAMPLE_ALIAS")?;
    cmd.READ_GROUP_ID = a.nullable("READ_GROUP_ID")?;
    cmd.LIBRARY_NAME = a.nullable("LIBRARY_NAME")?;
    cmd.SEQUENCING_CENTER = a.nullable("SEQUENCING_CENTER")?;
    cmd.RUN_START_DATE = a
        .nullable("RUN_START_DATE")?
        .map(|text| IlluminaBasecallsToSam::parseRunStartDate(text).ok_or("Invalid RUN_START_DATE"))
        .transpose()?;
    cmd.PLATFORM = a.nullable("PLATFORM")?;
    cmd.INCLUDE_BC_IN_RG_TAG = a.get("INCLUDE_BC_IN_RG_TAG")?;
    cmd.BARCODE_PARAMS = a.nullable("BARCODE_PARAMS")?;
    cmd.LIBRARY_PARAMS = a.nullable("LIBRARY_PARAMS")?;
    cmd.ADAPTERS_TO_CHECK = a.constants("ADAPTERS_TO_CHECK", adapter)?;
    cmd.FIVE_PRIME_ADAPTER = a.nullable("FIVE_PRIME_ADAPTER")?;
    cmd.THREE_PRIME_ADAPTER = a.nullable("THREE_PRIME_ADAPTER")?;
    cmd.NUM_PROCESSORS = a.nullable("NUM_PROCESSORS")?;
    cmd.FIRST_TILE = a.nullable("FIRST_TILE")?;
    cmd.TILE_LIMIT = a.nullable("TILE_LIMIT")?;
    cmd.PROCESS_SINGLE_TILE = a.nullable("PROCESS_SINGLE_TILE")?;
    cmd.APPLY_EAMSS_FILTER = a.get("APPLY_EAMSS_FILTER")?;
    cmd.MAX_READS_IN_RAM_PER_TILE = a.get("MAX_READS_IN_RAM_PER_TILE")?;
    // The validation replaces this one by the deprecated argument.
    cmd.MAX_RECORDS_IN_RAM = a.nullable("MAX_RECORDS_IN_RAM")?;
    cmd.INCLUDE_NON_PF_READS = a.get("INCLUDE_NON_PF_READS")?;
    cmd.IGNORE_UNEXPECTED_BARCODES = a.get("IGNORE_UNEXPECTED_BARCODES")?;
    cmd.MOLECULAR_INDEX_TAG = a.nullable("MOLECULAR_INDEX_TAG")?;
    cmd.MOLECULAR_INDEX_BASE_QUALITY_TAG = a.nullable("MOLECULAR_INDEX_BASE_QUALITY_TAG")?;
    cmd.TAG_PER_MOLECULAR_INDEX = a.list("TAG_PER_MOLECULAR_INDEX")?;
    cmd.BARCODE_POPULATION_STRATEGY = a.constant("BARCODE_POPULATION_STRATEGY", |name| {
        PopulateBarcode::VALUES
            .into_iter()
            .find(|v| v.name() == name)
            .ok_or("PopulateBarcode")
    })?;
    cmd.INCLUDE_BARCODE_QUALITY = a.get("INCLUDE_BARCODE_QUALITY")?;
    cmd.SORT = a.nullable("SORT")?;
    cmd.MATCH_BARCODES_INLINE = a.nullable("MATCH_BARCODES_INLINE")?;
    barcode_arguments(&mut cmd.base, a)?;
    Ok(cmd)
}

fn basecalls_to_fastq(a: Values) -> NativeResult<IlluminaBasecallsToFastq> {
    let mut cmd = IlluminaBasecallsToFastq::default();
    cmd.BARCODES_DIR = a.nullable("BARCODES_DIR")?;
    cmd.OUTPUT_PREFIX = a.nullable("OUTPUT_PREFIX")?;
    cmd.RUN_BARCODE = a.nullable("RUN_BARCODE")?;
    cmd.MACHINE_NAME = a.nullable("MACHINE_NAME")?;
    cmd.FLOWCELL_BARCODE = a.nullable("FLOWCELL_BARCODE")?;
    cmd.MULTIPLEX_PARAMS = a.nullable("MULTIPLEX_PARAMS")?;
    cmd.ADAPTERS_TO_CHECK = a.constants("ADAPTERS_TO_CHECK", adapter)?;
    cmd.FIVE_PRIME_ADAPTER = a.nullable("FIVE_PRIME_ADAPTER")?;
    cmd.THREE_PRIME_ADAPTER = a.nullable("THREE_PRIME_ADAPTER")?;
    cmd.NUM_PROCESSORS = a.nullable("NUM_PROCESSORS")?;
    cmd.FIRST_TILE = a.nullable("FIRST_TILE")?;
    cmd.TILE_LIMIT = a.nullable("TILE_LIMIT")?;
    cmd.APPLY_EAMSS_FILTER = a.get("APPLY_EAMSS_FILTER")?;
    cmd.SORT = a.nullable("SORT")?;
    cmd.MAX_READS_IN_RAM_PER_TILE = a.get("MAX_READS_IN_RAM_PER_TILE")?;
    // The validation replaces this one by the deprecated argument.
    cmd.MAX_RECORDS_IN_RAM = a.nullable("MAX_RECORDS_IN_RAM")?;
    cmd.INCLUDE_NON_PF_READS = a.get("INCLUDE_NON_PF_READS")?;
    cmd.IGNORE_UNEXPECTED_BARCODES = a.get("IGNORE_UNEXPECTED_BARCODES")?;
    cmd.READ_NAME_FORMAT = a.constant("READ_NAME_FORMAT", |name| {
        ReadNameFormat::VALUES
            .into_iter()
            .find(|v| v.name() == name)
            .ok_or("ReadNameFormat")
    })?;
    cmd.MATCH_BARCODES_INLINE = a.nullable("MATCH_BARCODES_INLINE")?;
    cmd.TRIMMING_QUALITY = a.nullable("TRIMMING_QUALITY")?;
    cmd.MIN_TRIMMED_LENGTH = a.nullable("MIN_TRIMMED_LENGTH")?;
    barcode_arguments(&mut cmd.args, a)?;
    Ok(cmd)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cli::dispatch::parse;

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
        let export = basecalls_to_fastq(parse(BASECALLS_TO_FASTQ, &args).unwrap()).unwrap();
        assert_eq!(export.args.LANE, Some(vec![3, 1]));
        assert_eq!(export.args.READ_STRUCTURE.as_deref(), Some("10T"));
        assert!(export.RUN_BARCODE.is_none());
        assert!(export.ADAPTERS_TO_CHECK.is_empty());
        assert_eq!(export.READ_NAME_FORMAT, Some(ReadNameFormat::CASAVA_1_8));
        let mut args = args.to_vec();
        args.extend(["--READ_NAME_FORMAT", "null", "--DISTANCE_MODE", "null"]);
        let export = basecalls_to_fastq(parse(BASECALLS_TO_FASTQ, &args).unwrap()).unwrap();
        assert!(export.READ_NAME_FORMAT.is_none());
        assert!(export.args.DISTANCE_MODE.is_none());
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
        let err = parse(BASECALLS_TO_FASTQ, &args).err().unwrap();
        assert_eq!(
            err.lines().next(),
            Some(
                "ERROR: Option 'OUTPUT_PREFIX' cannot be used in conjunction with option(s) MULTIPLEX_PARAMS"
            )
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
        let err = parse(BASECALLS_TO_SAM, &args).err().unwrap();
        assert_eq!(
            err,
            "Argument 'OUTPUT' cannot be used in conjunction with argument(s) LIBRARY_PARAMS"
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
        let export = basecalls_to_sam(parse(BASECALLS_TO_SAM, &args).unwrap()).unwrap();
        assert_eq!(export.PLATFORM.as_deref(), Some("ILLUMINA"));
        use IlluminaAdapterId::{DUAL_INDEXED, FLUIDIGM, INDEXED, NEXTERA_V2};
        assert_eq!(
            export.ADAPTERS_TO_CHECK,
            [INDEXED, DUAL_INDEXED, NEXTERA_V2, FLUIDIGM]
        );
        args.push("PLATFORM=null");
        let export = basecalls_to_sam(parse(BASECALLS_TO_SAM, &args).unwrap()).unwrap();
        assert!(export.PLATFORM.is_none());
        args.extend([
            "ADAPTERS_TO_CHECK=null",
            "ADAPTERS_TO_CHECK=INDEXED",
            "BARCODE_POPULATION_STRATEGY=null",
            "RUN_START_DATE=Wed Dec 31 16:00:00 PST 1969",
        ]);
        let export = basecalls_to_sam(parse(BASECALLS_TO_SAM, &args).unwrap()).unwrap();
        assert_eq!(export.ADAPTERS_TO_CHECK, [INDEXED]);
        assert!(export.BARCODE_POPULATION_STRATEGY.is_none());
        assert_eq!(export.RUN_START_DATE, Some(0));
    }

    #[test]
    fn basecalls_run_start_uses_legacy_java_date_syntax() {
        let parse_run_start = IlluminaBasecallsToSam::parseRunStartDate;
        assert_eq!(parse_run_start("Jan 1 1970 00:00:00 GMT"), Some(0));
        assert_eq!(parse_run_start("01/01/1970 10:00 +1000"), Some(0));
        assert_eq!(parse_run_start("Wed Dec 31 16:00:00 PST 1969"), Some(0));
        assert_eq!(parse_run_start("01-Jan-1970 12:00 am UTC"), Some(0));
        assert_eq!(parse_run_start("1970-01-01T00:00:00Z"), None);
        assert_eq!(parse_run_start("1970-01-01"), None);
    }
}
