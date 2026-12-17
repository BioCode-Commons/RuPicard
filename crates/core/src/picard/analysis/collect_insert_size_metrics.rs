//! Port of `picard/analysis/CollectInsertSizeMetrics.java` (owner: T10).

use super::directed::insert_size_metrics_collector::{Settings, Unit};
use super::insert_size_metrics::COLUMNS;
use super::single_pass_sam_program::boolean;
use crate::helpers::hts_metrics2::{Groups, Pass, Plot, Report, pair_error, run};
use crate::helpers::hts_records::{exception, field};
use crate::picard::cmdline::command_line_program::{Clp, Program, check_r_installation};
use crate::picard::util::r_executor::{self, Process};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};

const HISTOGRAM: &str = "Histogram_FILE";
const SCRIPT: &str = "picard/analysis/insertSizeHistogram.R";
const CLASS: &str = "picard.analysis.CollectInsertSizeMetrics";
#[derive(Default)]
pub struct CollectInsertSizeMetrics;

fn minimum<T: Transport>(clp: &mut Clp<'_, T>) -> Result<f32, Fault> {
    match field(clp, CLASS, "MINIMUM_PCT")? {
        Value::Float(f) => Ok(f32::from_bits(f)),
        _ => Err(Fault::Internal("missing MINIMUM_PCT".into())),
    }
}
impl<T: Transport> Program<T> for CollectInsertSizeMetrics {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        let mut errors = Vec::new();
        let min = minimum(clp)?;
        if !(0.0..=0.5).contains(&min) {
            let value = runtime::to_string(clp.ch, &Value::Float(min.to_bits()))?;
            let message = format!(
                "MINIMUM_PCT was set to {value}. It must be between 0 and 0.5 so all data categories don't get discarded."
            );
            errors.push(Some(JavaString::of(&message)));
        }
        if Plot::path(clp, CLASS, HISTOGRAM)?.is_some() {
            if r_executor::running_in_gatk_lite_docker(clp.ch)? {
                errors.push(Some(JavaString::of("The histogram file cannot be written because it requires R, which is not available in the GATK Lite Docker image.")));
            }
            if !check_r_installation(clp.ch, &mut Process, true)? {
                errors.push(Some(JavaString::of(
                    "R is not installed on this machine. It is required for creating the chart.",
                )));
            }
        }
        Ok((!errors.is_empty()).then_some(errors))
    }
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        run::<Collector, _>(clp)
    }
}
struct Collector {
    plot: Option<Plot>,
    settings: Settings,
    groups: Groups<Unit>,
}
impl Pass for Collector {
    const USES_NO_REF_READS: bool = false;
    fn setup<T: Transport>(
        clp: &mut Clp<'_, T>,
        header: &SAMFileHeader,
        input: &JavaString,
        output: &JavaString,
    ) -> Result<Self, Fault> {
        bytes::assert_file_is_writable(clp.ch, output)?;
        let plot = Plot::setup(clp, CLASS, HISTOGRAM, input)?;
        let mut width = |name| match field(clp, CLASS, name)? {
            Value::Int(i) => Ok(Some(i)),
            Value::Null => Ok(None),
            _ => Err(Fault::Internal(format!("invalid {name}"))),
        };
        let width_value = width("HISTOGRAM_WIDTH")?;
        let min_width = width("MIN_HISTOGRAM_WIDTH")?;
        let Value::Double(bits) = field(clp, CLASS, "DEVIATIONS")? else {
            return Err(Fault::Internal("missing DEVIATIONS".into()));
        };
        let settings = Settings {
            minimum: minimum(clp)?,
            width: width_value,
            min_width,
            deviations: f64::from_bits(bits),
            duplicates: boolean(clp, CLASS, "INCLUDE_DUPLICATES")?,
        };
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
        _reference: Option<&[u8]>,
    ) -> Result<(), Fault> {
        self.settings
            .accept(&mut self.groups, r)
            .map_err(|e| pair_error(ch, e))
    }
    fn finish<T: Transport>(self, clp: &mut Clp<'_, T>, output: &JavaString) -> Result<(), Fault> {
        let mut report = Report::default();
        let mut all = None;
        for (labels, unit) in self.groups.units() {
            let total = unit
                .emit(&self.settings, labels, &mut report)
                .map_err(Fault::Internal)?;
            if all.is_none() && self.groups.all_reads().is_some() {
                all = Some(Value::double(total));
            }
        }
        if report.histograms.is_empty() {
            runtime::log(
                clp.ch,
                CLASS,
                runtime::Level::Warning,
                None,
                &[
                    Value::str("All data categories were discarded because they contained < "),
                    Value::Float(self.settings.minimum.to_bits()),
                    Value::str(" of the total aligned paired data."),
                ],
            )?;
            runtime::log(
                clp.ch,
                CLASS,
                runtime::Level::Warning,
                None,
                &[
                    Value::str("Total mapped pairs in all categories: "),
                    all.unwrap_or(Value::str("null")),
                ],
            )?;
            return Ok(());
        }
        report.write(
            clp,
            output,
            "picard.analysis.InsertSizeMetrics",
            COLUMNS,
            "insert_size",
        )?;
        if let Some(plot) = self.plot {
            let mut width = self.settings.width;
            if width.is_none()
                && let Some(mut upper) = self.settings.min_width
            {
                for (_, h) in &report.histograms {
                    let max = h.getMax().map_err(|e| {
                        exception(clp.ch, "java.lang.NullPointerException", Some(e))
                    })?;
                    upper = upper.max(max as i32);
                }
                width = Some(upper);
            }
            plot.draw(clp.ch, SCRIPT, output, width)?;
        }
        Ok(())
    }
}
