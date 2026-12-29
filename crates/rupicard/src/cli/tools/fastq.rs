//! Commands of the Java package `picard.fastq`: from the parsed arguments to the command's Rust type.

use crate::cli::command::{Command, Values, policy, validated};
use rupicard_core::picard::cmdline::command_line_program::NativeResult;
use rupicard_core::picard::fastq::bam_to_bfq::BamToBfq;

/// Binds the arguments of a command of this package.
pub(in crate::cli) fn bind(tool: &'static str, a: Values) -> NativeResult<Box<dyn Command>> {
    match tool {
        "BamToBfq" => {
            let job = BamToBfq {
                flowcell_barcode: a.nullable("FLOWCELL_BARCODE")?,
                output_file_prefix: a.nullable("OUTPUT_FILE_PREFIX")?,
                read_name_prefix: a.nullable("READ_NAME_PREFIX")?,
                run_barcode: a.nullable("RUN_BARCODE")?,
                reference_sequence: a.nullable("REFERENCE_SEQUENCE")?,
                lane: a.nullable("LANE")?,
                paired_run: a.nullable("PAIRED_RUN")?,
                clip_adapters: a.get("CLIP_ADAPTERS")?,
                bases_to_write: a.nullable("BASES_TO_WRITE")?,
                reads_to_align: a.nullable("READS_TO_ALIGN")?,
                read_chunk_size: a.nullable("READ_CHUNK_SIZE")?,
                include_non_pf_reads: a.nullable("INCLUDE_NON_PF_READS")?,
            };
            Ok(validated(
                job,
                |job| job.customCommandLineValidation(),
                move |job, state| {
                    policy(state)?;
                    job.doWork(&a.file("INPUT")?, a.get("ANALYSIS_DIR")?)
                },
            ))
        }
        _ => Err(format!("Unsupported standalone command {tool}").into()),
    }
}
