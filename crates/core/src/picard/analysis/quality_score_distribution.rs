//! Port of `picard/analysis/QualityScoreDistribution.java` (owner: T10).

use std::collections::BTreeMap;

use ruhtsjdk::htsjdk::samtools::{SAMRecord, util::SequenceUtil};
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::wire::JavaString;
use rupicard_spi::bytes;

use super::single_pass_sam_program::{
    Chart, Collector, Filters, Metrics, ReadError, boolean, run, validate_chart,
};
use crate::picard::cmdline::command_line_program::{Clp, Program};

const CLASS: &str = "picard.analysis.QualityScoreDistribution";

#[derive(Default)]
pub struct QualityScoreDistribution;

impl<T: Transport> Program<T> for QualityScoreDistribution {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        validate_chart(clp, CLASS)
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        run::<Distribution, _>(clp)
    }
}

struct Distribution {
    filters: Filters,
    include_no_calls: bool,
    q: [i64; 128],
    oq: [i64; 128],
}

fn increment(counts: &mut [i64; 128], quality: u8) -> Result<(), ReadError> {
    let slot = counts
        .get_mut(usize::from(quality))
        .ok_or(ReadError::Bounds(i32::from(quality as i8), 128))?;
    *slot = slot.wrapping_add(1);
    Ok(())
}

fn bins(counts: &[i64; 128]) -> BTreeMap<i32, f64> {
    counts
        .iter()
        .enumerate()
        .filter(|(_, n)| **n > 0)
        .map(|(i, n)| (i as i32, *n as f64))
        .collect()
}

impl Collector for Distribution {
    const CHART: Option<Chart> = Some(Chart {
        class: CLASS,
        script: "qualityScoreDistribution.R",
        failure_name: "qualityScoreDistribution.R",
        warn_without_chart: false,
    });

    fn has_plot_data(&self) -> bool {
        self.q.iter().chain(&self.oq).any(|&count| count > 0)
    }

    fn setup<T: Transport>(clp: &mut Clp<'_, T>, output: &JavaString) -> Result<Self, Fault> {
        bytes::assert_file_is_writable(clp.ch, output)?;
        Ok(Self {
            filters: Filters::new(clp, CLASS)?,
            include_no_calls: boolean(clp, CLASS, "INCLUDE_NO_CALLS")?,
            q: [0; 128],
            oq: [0; 128],
        })
    }

    fn accept(&mut self, rec: &SAMRecord) -> Result<(), ReadError> {
        if self.filters.skip(rec) {
            return Ok(());
        }
        let bases = rec.getReadBases().unwrap_or_default();
        let quals = rec.getBaseQualities().unwrap_or_default();
        let original = rec.getOriginalBaseQualities()?;
        // Stock iterates QUAL, even when a lenient reader returned a
        // shorter SEQ or OQ. INCLUDE_NO_CALLS short-circuits the SEQ access.
        for (i, &q) in quals.iter().enumerate() {
            if !self.include_no_calls {
                let base = bases
                    .get(i)
                    .ok_or(ReadError::Bounds(i as i32, bases.len()))?;
                if SequenceUtil::isNoCall(*base) {
                    continue;
                }
            }
            increment(&mut self.q, q)?;
            if let Some(oq) = &original {
                let quality = oq.get(i).ok_or(ReadError::Bounds(i as i32, oq.len()))?;
                increment(&mut self.oq, *quality)?;
            }
        }
        Ok(())
    }

    fn finish<T: Transport>(self, clp: &mut Clp<'_, T>, output: &JavaString) -> Result<(), Fault> {
        let columns = [
            ("COUNT_OF_Q", bins(&self.q)),
            ("COUNT_OF_OQ", bins(&self.oq)),
        ];
        Metrics::open(clp, output)?.histograms("java.lang.Byte", "QUALITY", &columns)
    }
}
