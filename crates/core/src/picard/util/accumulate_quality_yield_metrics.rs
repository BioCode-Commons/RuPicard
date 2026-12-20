//! Port of `picard/util/AccumulateQualityYieldMetrics.java` (owner: T10).

use ruhtsjdk::htsjdk::samtools::util::FormatValue;
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};

use crate::helpers::hts_batch::{MERGEABLE, cast_error, read_beans};
use crate::helpers::hts_metrics2::{open_metrics, write_metrics};
use crate::helpers::hts_records::{exception, field, file};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;
use ruhtsjdk::htsjdk::samtools::metrics::MetricBase;
use rupicard_boundary::channel::Channel;

const CLASS: &str = "picard.util.AccumulateQualityYieldMetrics";

#[derive(Default)]
pub struct AccumulateQualityYieldMetrics;

impl<T: Transport> Program<T> for AccumulateQualityYieldMetrics {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let output = JavaString::of(&file(clp, CLASS, "OUTPUT")?);
        bytes::assert_file_is_writable(clp.ch, &output)?;
        let Value::List(inputs) = field(clp, CLASS, "INPUT")? else {
            return Err(Fault::Internal("missing INPUT".into()));
        };
        let mut sums = [0i64; 11];
        for input in inputs {
            let Value::File(path) = input else {
                return Err(Fault::Internal("non-file INPUT".into()));
            };
            let row = read_first(clp.ch, &path)?;
            match row.getClassName() {
                QUALITY => (),
                name if MERGEABLE.contains(&name) => {
                    return Err(picard_exception(
                        clp.ch,
                        &JavaString::of("Only objects of the same type can be merged"),
                    ));
                }
                name => {
                    return Err(cast_error(
                        clp.ch,
                        name,
                        "picard.analysis.MergeableMetricBase",
                    ));
                }
            }
            // Schema order, including fields omitted in this file. The one
            // int is derived, so the per-file value never contributes.
            for (sum, field) in sums.iter_mut().zip(row.fields()) {
                if let FormatValue::Long(value) = field.value {
                    *sum = sum.wrapping_add(value);
                }
            }
        }
        sums[2] = if sums[0] == 0 {
            0
        } else {
            i64::from(sums[3].wrapping_div(sums[0]) as i32)
        };
        let output_file = open_metrics(clp.ch, &output)?;
        let row = runtime::format(
            clp.ch,
            "%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d",
            &sums.map(Value::Long),
        )?;
        // Stock constructs a fresh MetricsFile without command headers.
        write_metrics(
            output_file,
            &format!("\n## METRICS CLASS\t{QUALITY}\n{COLUMNS}\n{row}\n\n\n"),
        )?;
        Ok(0)
    }
}

const QUALITY: &str = "picard.analysis.CollectQualityYieldMetrics$QualityYieldMetrics";
const COLUMNS: &str = concat!(
    "TOTAL_READS\tPF_READS\tREAD_LENGTH\tTOTAL_BASES\tPF_BASES\t",
    "Q20_BASES\tPF_Q20_BASES\tQ30_BASES\tPF_Q30_BASES\t",
    "Q20_EQUIVALENT_YIELD\tPF_Q20_EQUIVALENT_YIELD"
);
fn read_first<T: Transport>(ch: &mut Channel<T>, path: &JavaString) -> Result<MetricBase, Fault> {
    read_beans(ch, &path.to_string_lossy())?
        .into_iter()
        .next()
        .ok_or_else(|| {
            exception(
                ch,
                "java.lang.IndexOutOfBoundsException",
                Some("Index 0 out of bounds for length 0".into()),
            )
        })
}
