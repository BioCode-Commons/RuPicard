//! Port of `picard/analysis/CollectBaseDistributionByCycle.java` (owner: T10).

use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::wire::JavaString;

use super::base_distribution_by_cycle_metrics::{self as bean, BaseDistributionByCycleMetrics};
use super::single_pass_sam_program::{
    Chart, Collector, Filters, Metrics, ReadError, run, validate_chart,
};
use crate::picard::cmdline::command_line_program::{Clp, Program};

const CLASS: &str = "picard.analysis.CollectBaseDistributionByCycle";

#[derive(Default)]
pub struct CollectBaseDistributionByCycle;

impl<T: Transport> Program<T> for CollectBaseDistributionByCycle {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        validate_chart(clp, CLASS)
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        run::<BaseCounts, _>(clp)
    }
}

#[derive(Clone, Default)]
struct Cycle {
    bases: [i64; 5],
    count: i64,
}

// HistogramGenerator.baseToInt. The fifth counter includes every other
// symbol, including ambiguous bases. Fold case once when building the table.
const BASE_INDEX: [u8; 256] = {
    let mut index = [4; 256];
    let mut i = 0;
    while i < 4 {
        index[b"ACGT"[i] as usize] = i as u8;
        index[b"acgt"[i] as usize] = i as u8;
        i += 1;
    }
    index
};

struct BaseCounts {
    filters: Filters,
    ends: [Vec<Cycle>; 2],
    seen: bool,
}

impl Collector for BaseCounts {
    const CHART: Option<Chart> = Some(Chart {
        class: CLASS,
        script: "baseDistributionByCycle.R",
        failure_name: "nucleotideDistributionByCycle.R",
        warn_without_chart: true,
    });

    fn has_plot_data(&self) -> bool {
        self.seen
    }

    fn setup<T: Transport>(clp: &mut Clp<'_, T>, _output: &JavaString) -> Result<Self, Fault> {
        Ok(Self {
            filters: Filters::new(clp, CLASS)?,
            ends: Default::default(),
            seen: false,
        })
    }

    fn accept(&mut self, rec: &SAMRecord) -> Result<(), ReadError> {
        if self.filters.skip(rec) {
            return Ok(());
        }
        let Some(bases) = rec.getReadBases() else {
            return Ok(());
        };
        // Picard grows its one-based arrays to length + 1, so even a
        // zero-length read makes isEmpty() false.
        self.seen = true;
        let second = rec.getReadPairedFlag() && rec.getSecondOfPairFlag()?;
        let end = &mut self.ends[usize::from(second)];
        if end.len() < bases.len() {
            end.resize(bases.len(), Cycle::default());
        }
        let read = &mut end[..bases.len()];
        let add = |(cycle, &base): (&mut Cycle, &u8)| {
            let index = usize::from(BASE_INDEX[usize::from(base)]);
            cycle.bases[index] = cycle.bases[index].wrapping_add(1);
            cycle.count = cycle.count.wrapping_add(1);
        };
        if rec.getReadNegativeStrandFlag() {
            read.iter_mut().rev().zip(bases).for_each(add);
        } else {
            read.iter_mut().zip(bases).for_each(add);
        }
        Ok(())
    }

    fn finish<T: Transport>(self, clp: &mut Clp<'_, T>, output: &JavaString) -> Result<(), Fault> {
        let mut metrics = Metrics::open(clp, output)?;
        let mut offset = 0_i32;
        let mut has_rows = false;
        for (end, cycles) in self.ends.iter().enumerate() {
            for (i, counts) in cycles.iter().enumerate() {
                if counts.count == 0 {
                    continue;
                }
                if !has_rows {
                    metrics.bean(bean::CLASS, bean::COLUMNS)?;
                    has_rows = true;
                }
                let cycle = offset.wrapping_add(i as i32).wrapping_add(1);
                let row = BaseDistributionByCycleMetrics {
                    read_end: (end + 1) as i32,
                    cycle,
                    percentages: counts.bases.map(|n| 100.0 * n as f64 / counts.count as f64),
                };
                metrics.row(row.values())?;
            }
            // Each included read contributes every cycle through its length.
            offset = cycles.len() as i32;
        }
        metrics.finish_bean()
    }
}
