//! Port of `picard/analysis/MeanQualityByCycle.java` (owner: T10).

use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::wire::JavaString;

use super::histogram_generator::HistogramGenerator;
use super::single_pass_sam_program::{Collector, Filters, Metrics, ReadError, run};
use crate::picard::cmdline::command_line_program::{Clp, Program};

const CLASS: &str = "picard.analysis.MeanQualityByCycle";

#[derive(Default)]
pub struct MeanQualityByCycle;

impl<T: Transport> Program<T> for MeanQualityByCycle {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        run::<Means, _>(clp)
    }
}

struct Means {
    filters: Filters,
    q: HistogramGenerator,
    oq: HistogramGenerator,
}

impl Collector for Means {
    fn setup<T: Transport>(clp: &mut Clp<'_, T>, _output: &JavaString) -> Result<Self, Fault> {
        // Only CHART_OUTPUT would have a writability check here.
        Ok(Self {
            filters: Filters::new(clp, CLASS)?,
            q: HistogramGenerator::default(),
            oq: HistogramGenerator::default(),
        })
    }

    fn accept(&mut self, rec: &SAMRecord) -> Result<(), ReadError> {
        if !self.filters.skip(rec) {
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
