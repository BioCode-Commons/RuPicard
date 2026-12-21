//! Merge the first QualityYieldMetrics bean from each fully parsed input.
use crate::helpers::hts_batch::{MERGEABLE, read_native_beans};
use crate::picard::{
    analysis::collect_quality_yield_metrics::QualityYieldMetrics,
    cmdline::command_line_program::{NativeResult, check_files},
};
use ruhtsjdk::htsjdk::samtools::{metrics::MetricsFile, util::IOUtil};

pub struct AccumulateQualityYieldMetrics;
#[allow(non_snake_case)]
impl AccumulateQualityYieldMetrics {
    pub fn doWork(inputs: &[String], output: &str) -> NativeResult<()> {
        IOUtil::assertFileIsWritable(output)?;
        if inputs.is_empty() {
            return Err("Missing required INPUT".into());
        }
        let mut result = QualityYieldMetrics::withOriginalQualities(false);
        for input in inputs {
            check_files(&[input], Some(output))?;
            let rows = read_native_beans(input)?;
            let row = rows.first().ok_or("Index 0 out of bounds for length 0")?;
            if !MERGEABLE.contains(&row.getClassName()) {
                return Err(format!(
                    "class {} cannot be cast to class picard.analysis.MergeableMetricBase",
                    row.getClassName()
                )
                .into());
            }
            result.merge(&QualityYieldMetrics::from_row(row)?)?;
        }
        result.calculateDerivedFields();
        let mut file = MetricsFile::<i32>::new();
        file.addMetric(result.row());
        Ok(file.writeFile(output)?)
    }
}
