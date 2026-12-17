//! Port of `picard/analysis/CollectRrbsMetrics.java` (owner: T30).

use super::rrbs_metrics_collector::{Counts, Settings};
use super::single_pass_sam_program::boolean;
use crate::helpers::hts_metrics2::pair_error;
use crate::helpers::hts_metrics3::integer;
use crate::helpers::hts_records::{self as hts, Progress, exception, field};
use crate::picard::cmdline::command_line_program::{Clp, Program, check_r_installation};
use crate::picard::nio::picard_hts_path::PicardHtsPath;
use crate::picard::picard_exception::picard_exception;
use crate::picard::util::r_executor::{self, Process};
use ruhtsjdk::htsjdk::samtools::{
    SamReader, SamReaderFactory, SortOrder, ValidationStringency,
    reference::ReferenceSequenceFileWalker,
};
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};

const CLASS: &str = "picard.analysis.CollectRrbsMetrics";
const SUMMARY: &str = concat!(
    "READS_ALIGNED\tNON_CPG_BASES\tNON_CPG_CONVERTED_BASES\tPCT_NON_CPG_BASES_CONVERTED\t",
    "CPG_BASES_SEEN\tCPG_BASES_CONVERTED\tPCT_CPG_BASES_CONVERTED\tMEAN_CPG_COVERAGE\tMEDIAN_CPG_COVERAGE\t",
    "READS_WITH_NO_CPG\tREADS_IGNORED_SHORT\tREADS_IGNORED_MISMATCHES\tSAMPLE\tLIBRARY\tREAD_GROUP"
);
const DETAIL: &str = "SEQUENCE_NAME\tPOSITION\tTOTAL_SITES\tCONVERTED_SITES\tPCT_CONVERTED\tSAMPLE\tLIBRARY\tREAD_GROUP";

#[derive(Default)]
pub struct CollectRrbsMetrics;
impl<T: Transport> Program<T> for CollectRrbsMetrics {
    fn reference_hts_path(&mut self, clp: &mut Clp<'_, T>) -> Result<Option<PicardHtsPath>, Fault> {
        clp.file_reference_hts_path(
            "picard.analysis.CollectRrbsMetrics$CollectRrbsMetricsReferenceArgumentCollection",
            "REFERENCE",
        )
    }
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        let plot = !boolean(clp, CLASS, "DO_NOT_CREATE_PLOTS")?;
        if !check_r_installation(clp.ch, &mut Process, plot)? {
            return Ok(Some(vec![Some(JavaString::of(
                "R is not installed on this machine. It is required for creating the chart.",
            ))]));
        }
        Ok(None)
    }
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = JavaString::of(&hts::file(clp, CLASS, "INPUT")?);
        let reference = clp
            .reference_sequence
            .clone()
            .ok_or_else(|| Fault::Internal("missing reference".into()))?;
        let Value::Str(prefix) = field(clp, CLASS, "METRICS_FILE_PREFIX")? else {
            return Err(Fault::Internal("missing prefix".into()));
        };
        let mut prefix = prefix.to_string_lossy();
        if !prefix.ends_with('.') {
            prefix.push('.');
        }
        let [summary, detail, chart] =
            ["rrbs_summary_metrics", "rrbs_detail_metrics", "rrbs_qc.pdf"]
                .map(|s| JavaString::of(&format!("{prefix}{s}")));
        let plot = !boolean(clp, CLASS, "DO_NOT_CREATE_PLOTS")?;
        bytes::assert_file_is_writable(clp.ch, &summary)?;
        bytes::assert_file_is_writable(clp.ch, &detail)?;
        if plot {
            bytes::assert_file_is_writable(clp.ch, &chart)?;
        }
        let mut factory = SamReaderFactory::makeDefault();
        factory.setValidationStringency(
            ValidationStringency::valueOf(&hts::common(clp)?.validation_stringency)
                .map_err(Fault::Internal)?,
        );
        factory
            .referenceSequence(reference.to_string_lossy())
            .map_err(|e| exception(clp.ch, e.className(), e.getMessage()))?;
        let mut reader = factory
            .open(input.to_string_lossy())
            .map_err(|e| exception(clp.ch, e.className(), e.getMessage()))?;
        if !boolean(clp, CLASS, "ASSUME_SORTED")?
            && reader
                .getFileHeader()
                .is_some_and(|h| h.getSortOrder() != SortOrder::coordinate)
        {
            let path = runtime::file_absolute_path(clp.ch, &input)?;
            return Err(picard_exception(
                clp.ch,
                &JavaString::of(&format!(
                    "The input file {path} does not appear to be coordinate sorted"
                )),
            ));
        }
        let mut walker = ReferenceSequenceFileWalker::fromFile(reference.to_string_lossy())
            .map_err(|e| exception(clp.ch, e.getClassName(), e.getMessage().map(str::to_owned)))?;
        let mut progress = Progress::new(clp.ch)?;
        let Value::Double(rate) = field(clp, CLASS, "MAX_MISMATCH_RATE")? else {
            return Err(Fault::Internal("missing rate".into()));
        };
        let cfg = Settings {
            min_length: integer(clp, CLASS, "MINIMUM_READ_LENGTH")?,
            mismatch: f64::from_bits(rate),
            c_quality: integer(clp, CLASS, "C_QUALITY_THRESHOLD")?,
            next_quality: integer(clp, CLASS, "NEXT_BASE_QUALITY_THRESHOLD")?,
        };
        let names = match field(clp, CLASS, "SEQUENCE_NAMES")? {
            Value::List(v) => v,
            _ => vec![],
        };
        let mut counts = Counts::default();
        for r in reader.iterator().map_err(|e| hts::read_error(clp.ch, e))? {
            let rec = r.map_err(|e| hts::read_error(clp.ch, e))?;
            progress.record(clp.ch, CLASS, "Processed", &rec)?;
            if rec.getReadUnmappedFlag()
                || (!names.is_empty() && !names.contains(&Value::str(rec.getReferenceName())))
            {
                continue;
            }
            let index = rec
                .getReferenceIndex()
                .map_err(|e| pair_error(clp.ch, e.into()))?;
            let bases = walker
                .get(index)
                .map_err(|e| {
                    exception(clp.ch, e.getClassName(), e.getMessage().map(str::to_owned))
                })?
                .getBases();
            counts.accept(clp.ch, &cfg, &rec, bases)?;
        }
        let (s, d) = counts.reports();
        s.write(
            clp,
            &summary,
            "picard.analysis.RrbsSummaryMetrics",
            SUMMARY,
            "",
        )?;
        d.write(
            clp,
            &detail,
            "picard.analysis.RrbsCpgDetailMetrics",
            DETAIL,
            "",
        )?;
        if plot {
            let args = [
                runtime::file_absolute_path(clp.ch, &detail)?,
                runtime::file_absolute_path(clp.ch, &summary)?,
                JavaString::of(
                    &runtime::file_absolute_path(clp.ch, &chart)?
                        .to_string_lossy()
                        .replace('%', "%%"),
                ),
            ];
            r_executor::execute_from_classpath(
                clp.ch,
                &mut Process,
                "picard/analysis/rrbsQc.R",
                &args,
            )?;
        }
        let _ = reader.close();
        Ok(0)
    }
}
