//! Port of `picard/analysis/CollectQualityYieldMetrics.java` (owner: T10).

use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::bytes;

use super::single_pass_sam_program::{Collector, Metrics, ReadError, boolean, run};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;

const CLASS: &str = "picard.analysis.CollectQualityYieldMetrics";
const BEAN: &str = "picard.analysis.CollectQualityYieldMetrics$QualityYieldMetrics";
const COLUMNS: &str = concat!(
    "TOTAL_READS\tPF_READS\tREAD_LENGTH\tTOTAL_BASES\tPF_BASES\t",
    "Q20_BASES\tPF_Q20_BASES\tQ30_BASES\tPF_Q30_BASES\t",
    "Q20_EQUIVALENT_YIELD\tPF_Q20_EQUIVALENT_YIELD"
);

#[derive(Default)]
pub struct CollectQualityYieldMetrics;

impl<T: Transport> Program<T> for CollectQualityYieldMetrics {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        run::<QualityYieldMetricsCollector, _>(clp)
    }
}

struct QualityYieldMetricsCollector {
    original: bool,
    secondary: bool,
    supplementary: bool,
    all: Totals,
    pf: Totals,
}

#[derive(Default)]
struct Totals {
    reads: i64,
    bases: i64,
    q20: i64,
    q30: i64,
    quality_sum: i64,
}

impl Totals {
    fn add_read(&mut self, length: i32) {
        self.reads = self.reads.wrapping_add(1);
        self.bases = self.bases.wrapping_add(i64::from(length));
    }

    fn add_quality(&mut self, q: i8) {
        self.quality_sum = self.quality_sum.wrapping_add(i64::from(q));
        self.q20 = self.q20.wrapping_add(i64::from(q >= 20));
        self.q30 = self.q30.wrapping_add(i64::from(q >= 30));
    }

    fn read_length(&self) -> i32 {
        if self.reads == 0 {
            0
        } else {
            self.bases.wrapping_div(self.reads) as i32
        }
    }
}

impl Collector for QualityYieldMetricsCollector {
    fn setup<T: Transport>(clp: &mut Clp<'_, T>, output: &JavaString) -> Result<Self, Fault> {
        if boolean(clp, CLASS, "FLOW_MODE")? {
            return Err(picard_exception(
                clp.ch,
                &JavaString::of(
                    "FLOW_MODE is obsolete. Flow support now provided by CollectQualityYieldMetricsFlow",
                ),
            ));
        }
        bytes::assert_file_is_writable(clp.ch, output)?;
        Ok(Self {
            original: boolean(clp, CLASS, "USE_ORIGINAL_QUALITIES")?,
            secondary: boolean(clp, CLASS, "INCLUDE_SECONDARY_ALIGNMENTS")?,
            supplementary: boolean(clp, CLASS, "INCLUDE_SUPPLEMENTAL_ALIGNMENTS")?,
            all: Totals::default(),
            pf: Totals::default(),
        })
    }

    fn accept(&mut self, rec: &SAMRecord) -> Result<(), ReadError> {
        if (!self.secondary && rec.isSecondaryAlignment())
            || (!self.supplementary && rec.getSupplementaryAlignmentFlag())
        {
            return Ok(());
        }
        // Length is taken from SEQ, even if the selected quality vector
        // is absent or has a different length.
        let length = rec.getReadLength();
        self.all.add_read(length);
        let pf = !rec.getReadFailsVendorQualityCheckFlag();
        if pf {
            self.pf.add_read(length);
        }
        let oq = if self.original {
            rec.getOriginalBaseQualities()?
        } else {
            None
        };
        let quals = oq
            .as_deref()
            .or_else(|| rec.getBaseQualities())
            .unwrap_or_default();
        for &q in quals {
            self.all.add_quality(q as i8);
            if pf {
                self.pf.add_quality(q as i8);
            }
        }
        Ok(())
    }

    fn finish<T: Transport>(self, clp: &mut Clp<'_, T>, output: &JavaString) -> Result<(), Fault> {
        let mut metrics = Metrics::open(clp, output)?;
        metrics.bean(BEAN, COLUMNS)?;
        let (all, pf) = (self.all, self.pf);
        metrics.row([
            Value::Long(all.reads),
            Value::Long(pf.reads),
            Value::Int(all.read_length()),
            Value::Long(all.bases),
            Value::Long(pf.bases),
            Value::Long(all.q20),
            Value::Long(pf.q20),
            Value::Long(all.q30),
            Value::Long(pf.q30),
            Value::Long(all.quality_sum / 20),
            Value::Long(pf.quality_sum / 20),
        ])?;
        metrics.finish_bean()
    }
}
