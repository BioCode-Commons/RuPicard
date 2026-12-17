//! Port of `picard/analysis/directed/CollectTargetedPcrMetrics.java` (owner: T18).

use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::wire::JavaString;

use super::collect_targeted_metrics::{run, validate};
use crate::picard::cmdline::command_line_program::{Clp, Program};

#[derive(Default)]
pub struct CollectTargetedPcrMetrics;

impl<T: Transport> Program<T> for CollectTargetedPcrMetrics {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        validate(clp)
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        run::<Self, _>(clp)
    }
}
