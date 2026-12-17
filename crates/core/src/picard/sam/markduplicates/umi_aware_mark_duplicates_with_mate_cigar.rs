//! Port of `picard/sam/markduplicates/UmiAwareMarkDuplicatesWithMateCigar.java` (owner: T17).

use super::simple_mark_duplicates_with_mate_cigar::run;
use super::umi_aware_duplicate_set_iterator::Umis;
use super::umi_metrics::COLUMNS;
use crate::helpers::{hts_metrics2::Report, hts_records as hts};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::bytes;

const CLASS: &str = "picard.sam.markduplicates.UmiAwareMarkDuplicatesWithMateCigar";

#[derive(Default)]
pub struct UmiAwareMarkDuplicatesWithMateCigar;

impl<T: Transport> Program<T> for UmiAwareMarkDuplicatesWithMateCigar {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let path = JavaString::of(&hts::file(clp, CLASS, "UMI_METRICS_FILE")?);
        bytes::assert_file_is_writable(clp.ch, &path)?;
        let (Value::Str(tag), Value::Int(distance), Value::Bool(allow)) = (
            hts::field(clp, CLASS, "UMI_TAG_NAME")?,
            hts::field(clp, CLASS, "MAX_EDIT_DISTANCE_TO_JOIN")?,
            hts::field(clp, CLASS, "ALLOW_MISSING_UMIS")?,
        ) else {
            return Err(Fault::Internal("invalid UMI options".into()));
        };
        let mut u = Umis::new(tag.to_string_lossy(), distance, allow);
        let status = run(clp, Some(&mut u))?;
        Report {
            rows: u.rows,
            histograms: Vec::new(),
        }
        .write(
            clp,
            &path,
            "picard.sam.markduplicates.UmiMetrics",
            COLUMNS,
            "",
        )?;
        Ok(status)
    }
}
