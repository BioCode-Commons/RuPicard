//! Port of `picard/analysis/MeanQualityByCycle.java` (owner: T10).

use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::wire::JavaString;

use super::histogram_generator::HistogramGenerator;
use super::single_pass_sam_program::{
    Chart, Collector, Filters, Metrics, ReadError, run, validate_chart,
};
use crate::picard::cmdline::command_line_program::{Clp, Program};

const CLASS: &str = "picard.analysis.MeanQualityByCycle";

#[derive(Default)]
pub struct MeanQualityByCycle;

impl<T: Transport> Program<T> for MeanQualityByCycle {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        validate_chart(clp, CLASS)
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        run::<Means, _>(clp)
    }
}

struct Means {
    filters: Filters,
    seen: bool,
    q: HistogramGenerator,
    oq: HistogramGenerator,
}

impl Collector for Means {
    const CHART: Option<Chart> = Some(Chart {
        class: CLASS,
        script: "meanQualityByCycle.R",
        failure_name: "meanQualityByCycle.R",
        warn_without_chart: false,
    });

    fn has_plot_data(&self) -> bool {
        self.seen
    }

    fn setup<T: Transport>(clp: &mut Clp<'_, T>, _output: &JavaString) -> Result<Self, Fault> {
        Ok(Self {
            filters: Filters::new(clp, CLASS)?,
            seen: false,
            q: HistogramGenerator::default(),
            oq: HistogramGenerator::default(),
        })
    }

    fn accept(&mut self, rec: &SAMRecord) -> Result<(), ReadError> {
        if !self.filters.skip(rec) {
            // HistogramGenerator grows to length + 1 even for an empty QUAL.
            self.seen = true;
            self.q
                .add(rec, rec.getBaseQualities().unwrap_or_default())?;
            if let Some(oq) = rec.getOriginalBaseQualities()? {
                self.oq.add(rec, &oq)?;
            }
        }
        Ok(())
    }

    fn finish<T: Transport>(self, clp: &mut Clp<'_, T>, output: &JavaString) -> Result<(), Fault> {
        let columns = [
            ("MEAN_QUALITY", self.q.means()),
            ("MEAN_ORIGINAL_QUALITY", self.oq.means()),
        ];
        Metrics::open(clp, output)?.histograms("java.lang.Integer", "CYCLE", &columns)
    }
}
