//! CollectRawWgsMetrics overrides the WGS constructor defaults (including
//! the two caps) and the bean type. Barclay has already applied the former.
use super::collect_wgs_metrics::{Report, run};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use rupicard_boundary::channel::{Fault, Transport};

#[derive(Default)]
pub struct CollectRawWgsMetrics;

impl<T: Transport> Program<T> for CollectRawWgsMetrics {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        run(
            clp,
            Report::Single("picard.analysis.CollectRawWgsMetrics$RawWgsMetrics"),
        )
    }
}
