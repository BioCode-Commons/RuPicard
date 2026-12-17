//! Port of `picard/analysis/CollectAlignmentSummaryMetrics.java` (owner: T11).

use super::alignment_summary_metrics::COLUMNS;
use super::alignment_summary_metrics_collector::{Group, Settings};
use crate::helpers::hts_metrics2::{Groups, Pass, Plot, Report, pair_error, run};
use crate::picard::cmdline::argumentcollections::reference_argument_collection::default_hts_path;
use crate::picard::cmdline::command_line_program::{Clp, Program, check_r_installation};
use crate::picard::nio::picard_hts_path::PicardHtsPath;
use crate::picard::util::r_executor::{self, Process};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{
    arguments::{self, Handle, Target},
    bytes, runtime,
};

const HISTOGRAM: &str = "HISTOGRAM_FILE";
pub(super) const CLASS: &str = "picard.analysis.CollectAlignmentSummaryMetrics";
#[derive(Default)]
pub struct CollectAlignmentSummaryMetrics;

impl<T: Transport> Program<T> for CollectAlignmentSummaryMetrics {
    fn reference_hts_path(&mut self, clp: &mut Clp<'_, T>) -> Result<Option<PicardHtsPath>, Fault> {
        let Value::Object { handle, .. } = clp.field("referenceSequence")? else {
            return Err(Fault::Internal("missing reference collection".into()));
        };
        let v = arguments::field_get(
            clp.ch,
            Target::Object(Handle(handle)),
            "picard.analysis.CollectAlignmentSummaryMetrics$CollectAlignmentRefArgCollection",
            "REFERENCE_SEQUENCE",
        )?;
        runtime::release(clp.ch, handle)?;
        match v {
            Value::File(path) => default_hts_path(clp.ch, Some(&path)),
            Value::Null => Ok(None),
            _ => Err(Fault::Internal("non-file reference".into())),
        }
    }
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        if Plot::path(clp, CLASS, HISTOGRAM)?.is_some() {
            if r_executor::running_in_gatk_lite_docker(clp.ch)? {
                return Ok(Some(vec![Some(JavaString::of(
                    "The histogram file cannot be written because it requires R, which is not available in the GATK Lite Docker image.",
                ))]));
            }
            if !check_r_installation(clp.ch, &mut Process, true)? {
                return Ok(Some(vec![Some(JavaString::of(
                    "R is not installed on this machine. It is required for creating the chart.",
                ))]));
            }
        }
        Ok(None)
    }
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        run::<Collector, _>(clp)
    }
}
struct Collector {
    plot: Option<Plot>,
    settings: Settings,
    groups: Groups<Group>,
}
impl Pass for Collector {
    fn setup<T: Transport>(
        clp: &mut Clp<'_, T>,
        header: &SAMFileHeader,
        input: &JavaString,
        output: &JavaString,
    ) -> Result<Self, Fault> {
        bytes::assert_file_is_writable(clp.ch, output)?;
        // Routing admits only ALL_READS.
        let plot = Plot::setup(clp, CLASS, HISTOGRAM, input)?;
        if header.getSequenceDictionary().isEmpty() {
            let path = runtime::file_absolute_path(clp.ch, input)?;
            runtime::log(
                clp.ch,
                CLASS,
                runtime::Level::Warning,
                None,
                &[Value::str(&format!(
                    "{path} has no sequence dictionary. If any reads in the file are aligned, then alignment summary metrics collection will fail."
                ))],
            )?;
        }
        let settings = Settings::new(clp)?;
        if clp.reference_sequence.is_none() && settings.align {
            runtime::log(
                clp.ch,
                CLASS,
                runtime::Level::Warning,
                None,
                &[Value::str(
                    "Without a REFERENCE_SEQUENCE, metrics pertaining to mismatch rates will not be collected!",
                )],
            )?;
        }
        Ok(Self {
            plot,
            settings,
            groups: Groups::new(clp, CLASS, header)?,
        })
    }
    fn accept<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        r: &SAMRecord,
        reference: Option<&[u8]>,
    ) -> Result<(), Fault> {
        if !r.isSecondaryOrSupplementary() {
            let data = self.settings.measure(ch, r, reference)?;
            self.groups
                .accept(r, |group| group.add(&data))
                .map_err(|e| pair_error(ch, e))?;
        }
        Ok(())
    }
    fn finish<T: Transport>(self, clp: &mut Clp<'_, T>, output: &JavaString) -> Result<(), Fault> {
        let mut report = Report::default();
        for (names, g) in self.groups.units() {
            g.emit(clp.ch, &mut report, names, self.settings.align)?;
        }
        if let Some(all) = self.groups.all_reads() {
            all.histograms(&mut report);
        }
        report.write(
            clp,
            output,
            "picard.analysis.AlignmentSummaryMetrics",
            COLUMNS,
            "READ_LENGTH",
        )?;
        if let Some(plot) = self.plot {
            if report.histograms.iter().all(|(_, h)| h.isEmpty()) {
                runtime::log(
                    clp.ch,
                    CLASS,
                    runtime::Level::Warning,
                    None,
                    &[Value::str("No Read length histograms to plot.")],
                )?;
            } else {
                plot.draw(
                    clp.ch,
                    "picard/analysis/readLengthDistribution.R",
                    output,
                    None,
                )?;
            }
        }
        Ok(())
    }
}
