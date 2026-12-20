//! CollectWgsMetricsWithNonZeroCoverage. R installation and plotting are
//! requested only with CHART_OUTPUT, which stays on the stock route.
use super::collect_wgs_metrics::{Report, run};
use super::wgs_metrics::{COLUMNS, Counts};
use crate::helpers::hts_wgs::Metrics;
use crate::picard::cmdline::command_line_program::{Clp, Program};
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;

#[derive(Default)]
pub struct CollectWgsMetricsWithNonZeroCoverage;

impl<T: Transport> Program<T> for CollectWgsMetricsWithNonZeroCoverage {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        run(clp, Report::NonZero)
    }
}

pub(super) fn report<T: Transport>(
    clp: &mut Clp<'_, T>,
    output: &JavaString,
    counts: &mut Counts,
    samples: i32,
    with_bq: bool,
) -> Result<(), Fault> {
    let whole = counts.metrics(clp.ch, samples)?;
    // Save the old bin for the whole-genome column. The optional
    // sensitivity file also sees the updated unfiltered distribution.
    let zero = counts.high[0];
    counts.high[0] = 0;
    counts.depth[0] = 0;
    let nonzero = counts.metrics(clp.ch, samples)?;
    let mut metrics = Metrics::open(clp, output)?;
    metrics.bean(
        "picard.analysis.CollectWgsMetricsWithNonZeroCoverage$WgsMetricsWithNonZeroCoverage",
        &format!("CATEGORY\t{COLUMNS}"),
    )?;
    metrics.row(std::iter::once(Value::str("WHOLE_GENOME")).chain(whole))?;
    metrics.row(std::iter::once(Value::str("NON_ZERO_REGIONS")).chain(nonzero))?;
    let mut labels = String::from("coverage\tcount_WHOLE_GENOME\tcount_NON_ZERO_REGIONS");
    if with_bq {
        labels.push_str("\tunfiltered_baseq_count");
    }
    metrics.histogram(&labels)?;
    for i in 0..counts
        .high
        .len()
        .max(if with_bq { counts.baseq.len() } else { 0 })
    {
        let n = counts.high.get(i).copied().unwrap_or(0);
        let mut row = vec![
            Value::Int(i as i32),
            Value::Long(if i == 0 { zero } else { n }),
            Value::Long(n),
        ];
        if with_bq {
            row.push(Value::Long(counts.baseq.get(i).copied().unwrap_or(0)));
        }
        metrics.row(row)?;
    }
    metrics.finish(true)
}
