//! Merge the first QualityYieldMetrics bean from each fully parsed input.
use crate::helpers::exceptions;
use crate::helpers::hts_batch::{MERGEABLE, read_native_beans};
use crate::picard::{
    analysis::collect_quality_yield_metrics::QualityYieldMetrics,
    cmdline::command_line_program::{NativeResult, warn_if_replaced},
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
            warn_if_replaced([input], output);
            let rows = read_native_beans(input)?;
            let row = rows.first().ok_or_else(|| {
                exceptions::error(
                    "java.lang.IndexOutOfBoundsException",
                    "Index 0 out of bounds for length 0",
                )
            })?;
            if !MERGEABLE.contains(&row.getClassName()) {
                let (class, target) = (row.getClassName(), "picard.analysis.MergeableMetricBase");
                let message = format!(
                    "class {class} cannot be cast to class {target} ({class} and {target} are in unnamed module of loader 'app')"
                );
                return Err(exceptions::error("java.lang.ClassCastException", message).into());
            }
            result.merge(&QualityYieldMetrics::from_row(row)?)?;
        }
        result.calculateDerivedFields();
        let mut file = MetricsFile::<i32>::new();
        file.addMetric(result.row());
        Ok(file
            .writeFile(output)
            .map_err(|e| exceptions::metrics_file(output, e))?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::helpers::uncaught::describe;

    #[test]
    fn an_input_that_cannot_be_read_fails_where_java_reads_it() {
        let folder = std::env::temp_dir();
        let output = folder.join(format!("yield-{}", std::process::id()));
        let read = |input: &str| {
            let done =
                AccumulateQualityYieldMetrics::doWork(&[input.into()], output.to_str().unwrap());
            describe(&*done.unwrap_err())
        };
        let missing = "htsjdk.samtools.SAMException: Error opening file: /none/x\n\
                       Caused by: java.nio.file.NoSuchFileException: /none/x";
        assert_eq!(read("/none/x"), missing);
        let directory = "htsjdk.samtools.SAMException: Could not read metrics from reader.\n\
                         Caused by: java.io.IOException: Is a directory";
        assert_eq!(read(folder.to_str().unwrap()), directory);
        assert!(!output.exists());
    }
}
