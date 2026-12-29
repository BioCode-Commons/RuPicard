//! Commands of the Java package `picard.util`: from the parsed arguments to the command's Rust type.

use crate::cli::command::{Command, Values, command, validated};
use crate::cli::commands::BAIT_DESIGNER;
use rupicard_core::picard::cmdline::command_line_program::{CommandLineProgram, NativeResult};
use rupicard_core::picard::util::accumulate_quality_yield_metrics::AccumulateQualityYieldMetrics;
use rupicard_core::picard::util::bait_designer::{BaitDesigner, DesignStrategy};
use rupicard_core::picard::util::bed_to_interval_list::BedToIntervalList;
use rupicard_core::picard::util::interval_list::interval_list_scatter_mode::IntervalListScatterMode;
use rupicard_core::picard::util::interval_list_to_bed::IntervalListToBed;
use rupicard_core::picard::util::interval_list_tools::{Action, IntervalListTools};
use rupicard_core::picard::util::lift_over_interval_list::LiftOverIntervalList;
use rupicard_core::picard::util::scatter_intervals_by_ns::ScatterIntervalsByNs;

/// Binds the arguments of a command of this package.
pub(in crate::cli) fn bind(tool: &'static str, a: Values) -> NativeResult<Box<dyn Command>> {
    Ok(match tool {
        BAIT_DESIGNER => {
            let mut job = BaitDesigner::default();
            job.REFERENCE_SEQUENCE = a.nullable("REFERENCE_SEQUENCE")?;
            job.TARGETS = a.nullable("TARGETS")?;
            job.DESIGN_NAME = a.nullable("DESIGN_NAME")?;
            job.OUTPUT_DIRECTORY = a.nullable("OUTPUT_DIRECTORY")?;
            job.LEFT_PRIMER = a.nullable("LEFT_PRIMER")?;
            job.RIGHT_PRIMER = a.nullable("RIGHT_PRIMER")?;
            job.DESIGN_STRATEGY = a.constant("DESIGN_STRATEGY", |s| {
                DesignStrategy::parse(s).ok_or("DesignStrategy")
            })?;
            job.BAIT_SIZE = a.get("BAIT_SIZE")?;
            job.MINIMUM_BAITS_PER_TARGET = a.get("MINIMUM_BAITS_PER_TARGET")?;
            job.BAIT_OFFSET = a.get("BAIT_OFFSET")?;
            job.PADDING = a.get("PADDING")?;
            job.REPEAT_TOLERANCE = a.get("REPEAT_TOLERANCE")?;
            job.POOL_SIZE = a.get("POOL_SIZE")?;
            job.FILL_POOLS = a.get("FILL_POOLS")?;
            job.DESIGN_ON_TARGET_STRAND = a.get("DESIGN_ON_TARGET_STRAND")?;
            job.MERGE_NEARBY_TARGETS = a.get("MERGE_NEARBY_TARGETS")?;
            job.OUTPUT_AGILENT_FILES = a.get("OUTPUT_AGILENT_FILES")?;
            validated(
                job,
                |job| Ok(job.customCommandLineValidation()),
                |mut job, _| job.doWork(),
            )
        }
        "IntervalListTools" => {
            let action = a.nullable("ACTION")?.unwrap_or("CONCAT");
            let job = IntervalListTools {
                input: a.texts("INPUT")?,
                second_input: a.texts("SECOND_INPUT")?,
                output: a.nullable("OUTPUT")?,
                count_output: a.nullable("COUNT_OUTPUT")?,
                padding: a.get("PADDING")?,
                unique: a.get("UNIQUE")?,
                dont_merge_abutting: a.get("DONT_MERGE_ABUTTING")?,
                sort: a.get("SORT")?,
                action: Action::parse(action)?,
                comments: a.texts("COMMENT")?,
                scatter_count: a.get("SCATTER_COUNT")?,
                scatter_content: a.nullable("SCATTER_CONTENT")?,
                include_filtered: a.get("INCLUDE_FILTERED")?,
                band: a.get("BREAK_BANDS_AT_MULTIPLES_OF")?,
                mode: a.constant("SUBDIVISION_MODE", IntervalListScatterMode::parse)?,
                invert: a.get("INVERT")?,
                output_value: a.nullable("OUTPUT_VALUE")?,
                command_line: String::new(),
            };
            validated(
                job,
                move |job| {
                    a.dereference(
                        "ACTION",
                        r#"Cannot read field "takesSecondInput" because "this.ACTION" is null"#,
                    )?;
                    Ok(job.customCommandLineValidation())
                },
                |mut job, state| {
                    job.command_line = state.getCommandLine().unwrap_or_default().to_owned();
                    job.doWork()?;
                    Ok(0)
                },
            )
        }
        _ => command(move |state| run(tool, a, state)),
    })
}

/// The commands without their own validation.
fn run(tool: &str, a: Values, state: &CommandLineProgram) -> NativeResult<i32> {
    match tool {
        "AccumulateQualityYieldMetrics" => {
            AccumulateQualityYieldMetrics::doWork(a.texts("INPUT")?, a.get("OUTPUT")?)?
        }
        "FifoBuffer" => {
            let mut fifo = rupicard_core::picard::util::fifo_buffer::FifoBuffer::new();
            fifo.buffer_size = a.get("BUFFER_SIZE")?;
            fifo.io_size = a.get("IO_SIZE")?;
            fifo.debug_frequency = a.get("DEBUG_FREQUENCY")?;
            fifo.name = a.nullable("NAME")?;
            return fifo.doWork();
        }
        "ScatterIntervalsByNs" => ScatterIntervalsByNs::doWork(
            a.get("REFERENCE")?,
            a.get("OUTPUT")?,
            a.get("OUTPUT_TYPE")?,
            a.get("MAX_TO_MERGE")?,
        )?,
        "LiftOverIntervalList" => {
            return LiftOverIntervalList {
                input: a.get("INPUT")?,
                output: a.get("OUTPUT")?,
                sequence_dictionary: a.get("SEQUENCE_DICTIONARY")?,
                chain: a.get("CHAIN")?,
                min_liftover_pct: a.get("MIN_LIFTOVER_PCT")?,
                reject: a.nullable("REJECT")?,
            }
            .doWork();
        }
        "BedToIntervalList" => BedToIntervalList::doWork(
            a.get("INPUT")?,
            a.get("OUTPUT")?,
            a.get("SEQUENCE_DICTIONARY")?,
            a.get("SORT")?,
            a.get("UNIQUE")?,
            a.get("DROP_MISSING_CONTIGS")?,
            a.get("KEEP_LENGTH_ZERO_INTERVALS")?,
        )?,
        "IntervalListToBed" => IntervalListToBed::doWork(
            a.get("INPUT")?,
            a.get("OUTPUT")?,
            a.get("SORT")?,
            a.get("SCORE")?,
            &state.TMP_DIR,
        )?,
        _ => return Err(format!("Unsupported standalone command {tool}").into()),
    }
    Ok(0)
}
