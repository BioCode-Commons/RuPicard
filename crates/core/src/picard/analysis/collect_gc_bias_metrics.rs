//! Port of `picard/analysis/CollectGcBiasMetrics.java` (owner: T12).

use super::gc_bias_metrics_collector::Gc;
use super::single_pass_sam_program::{boolean, validate_chart};
use crate::helpers::hts_metrics2::{Pass, run};
use crate::helpers::hts_metrics3::integer;
use crate::helpers::hts_records::{field, file};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::util::r_executor::{self, Process};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};

const CLASS: &str = "picard.analysis.CollectGcBiasMetrics";
const DETAIL: &str = "ACCUMULATION_LEVEL\tREADS_USED\tGC\tWINDOWS\tREAD_STARTS\tMEAN_BASE_QUALITY\tNORMALIZED_COVERAGE\tERROR_BAR_WIDTH\tSAMPLE\tLIBRARY\tREAD_GROUP";
const SUMMARY: &str = concat!(
    "ACCUMULATION_LEVEL\tREADS_USED\tWINDOW_SIZE\tTOTAL_CLUSTERS\tALIGNED_READS\tAT_DROPOUT\tGC_DROPOUT\t",
    "GC_NC_0_19\tGC_NC_20_39\tGC_NC_40_59\tGC_NC_60_79\tGC_NC_80_100\tSAMPLE\tLIBRARY\tREAD_GROUP"
);
#[derive(Default)]
pub struct CollectGcBiasMetrics;
impl<T: Transport> Program<T> for CollectGcBiasMetrics {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        validate_chart(clp, CLASS)
    }
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        run::<Collector, _>(clp)
    }
}
pub(crate) struct Collector {
    gc: Gc,
    summary: JavaString,
    plot: Option<JavaString>,
    width: i32,
}
impl Pass for Collector {
    fn setup<T: Transport>(
        clp: &mut Clp<'_, T>,
        _: &SAMFileHeader,
        _: &JavaString,
        _: &JavaString,
    ) -> Result<Self, Fault> {
        let plot = match field(clp, CLASS, "CHART_OUTPUT")? {
            Value::File(p) => {
                bytes::assert_file_is_writable(clp.ch, &p)?;
                Some(p)
            }
            _ => None,
        };
        let summary = JavaString::of(&file(clp, CLASS, "SUMMARY_OUTPUT")?);
        bytes::assert_file_is_writable(clp.ch, &summary)?;
        let width = integer(clp, CLASS, "SCAN_WINDOW_SIZE")?;
        let bisulfite = boolean(clp, CLASS, "IS_BISULFITE_SEQUENCED")?;
        let unique = boolean(clp, CLASS, "ALSO_IGNORE_DUPLICATES")?;
        let reference = clp
            .reference_sequence
            .as_ref()
            .ok_or_else(|| Fault::Internal("missing reference".into()))?;
        let gc = Gc::new(clp.ch, reference, width as usize, bisulfite, unique)?;
        Ok(Self {
            gc,
            summary,
            plot,
            width,
        })
    }
    fn accept<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        rec: &SAMRecord,
        reference: Option<&[u8]>,
    ) -> Result<(), Fault> {
        self.gc.accept(ch, rec, reference)
    }
    fn finish<T: Transport>(self, clp: &mut Clp<'_, T>, output: &JavaString) -> Result<(), Fault> {
        let (details, summary) = self.gc.reports(clp.ch)?;
        details.write(
            clp,
            output,
            "picard.analysis.GcBiasDetailMetrics",
            DETAIL,
            "",
        )?;
        summary.write(
            clp,
            &self.summary,
            "picard.analysis.GcBiasSummaryMetrics",
            SUMMARY,
            "",
        )?;
        if let Some(plot) = self.plot {
            let args = [
                runtime::file_absolute_path(clp.ch, output)?,
                runtime::file_absolute_path(clp.ch, &self.summary)?,
                JavaString::of(
                    &runtime::file_absolute_path(clp.ch, &plot)?
                        .to_string_lossy()
                        .replace('%', "%%"),
                ),
                runtime::to_string(clp.ch, &Value::Int(self.width))?,
            ];
            r_executor::execute_from_classpath(
                clp.ch,
                &mut Process,
                "picard/analysis/gcBias.R",
                &args,
            )?;
        }
        Ok(())
    }
}
