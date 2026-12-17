//! Port of `picard/sam/util/SAMComparisonArgumentCollection.java` (owner: T22).

use crate::helpers::hts_records;
use crate::picard::cmdline::command_line_program::Clp;
use rupicard_boundary::{
    channel::{Fault, Transport},
    value::Value,
};
use rupicard_spi::{
    arguments::{self, Handle, Target},
    runtime,
};

pub(crate) struct Options {
    pub lenient_header: bool,
    pub lenient_dup: bool,
    pub low_mq: bool,
    pub unknown_mq: bool,
    pub threshold: i32,
    pub compare_mq: bool,
}

impl Options {
    pub fn read<T: Transport>(clp: &mut Clp<'_, T>) -> Result<Self, Fault> {
        let Value::Object { handle, .. } = hts_records::field(
            clp,
            "picard.sam.CompareSAMs",
            "samComparisonArgumentCollection",
        )?
        else {
            return Err(Fault::Internal("missing comparison arguments".into()));
        };
        let mut get = |field| {
            arguments::field_get(
                clp.ch,
                Target::Object(Handle(handle)),
                "picard.sam.util.SAMComparisonArgumentCollection",
                field,
            )
        };
        let Value::Int(threshold) = get("LOW_MQ_THRESHOLD")? else {
            return Err(Fault::Internal("missing LOW_MQ_THRESHOLD".into()));
        };
        let mut flag = |field| match get(field)? {
            Value::Bool(b) => Ok(b),
            _ => Err(Fault::Internal(format!("missing {field}"))),
        };
        let options = Self {
            lenient_header: flag("LENIENT_HEADER")?,
            lenient_dup: flag("LENIENT_DUP")?,
            low_mq: flag("LENIENT_LOW_MQ_ALIGNMENT")?,
            unknown_mq: flag("LENIENT_UNKNOWN_MQ_ALIGNMENT")?,
            threshold,
            compare_mq: flag("COMPARE_MQ")?,
        };
        runtime::release(clp.ch, handle)?;
        Ok(options)
    }
}
