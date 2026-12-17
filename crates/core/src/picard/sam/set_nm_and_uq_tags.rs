//! Port of `picard/sam/SetNmAndUqTags.java` (owner: T02).

//! The deprecated Picard class inherits the complete command from
//! SetNmMdAndUqTags. Its own carrier supplies the help and warning text.
use rupicard_boundary::channel::{Fault, Transport};

use super::set_nm_md_and_uq_tags::SetNmMdAndUqTags;
use crate::picard::cmdline::command_line_program::{Clp, Program};

#[derive(Default)]
pub struct SetNmAndUqTags;

impl<T: Transport> Program<T> for SetNmAndUqTags {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        SetNmMdAndUqTags.do_work(clp)
    }
}
