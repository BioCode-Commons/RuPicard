//! Port of `picard/reference/NonNFastaSize.java` (owner: T06).

use crate::helpers::{
    hts_intervals::{interval_open_error, io_exception, unmapped},
    hts_records::{exception, field, paths},
    hts_records2::sam_error,
};
use crate::picard::{
    cmdline::command_line_program::{Clp, Program},
    picard_exception::picard_exception_from,
};
use ruhtsjdk::htsjdk::samtools::{
    reference::ReferenceSequenceFileFactory,
    util::{
        IntervalList, IntervalListReferenceSequenceMask, ReferenceSequenceMask,
        WholeGenomeReferenceSequenceMask,
    },
};
use rupicard_boundary::{
    channel::{Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::runtime;
use std::{fs::File, io::Write};

const CLASS: &str = "picard.reference.NonNFastaSize";
#[derive(Default)]
pub struct NonNFastaSize;

impl<T: Transport> Program<T> for NonNFastaSize {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let (input, output) = paths(clp, CLASS)?;
        let intervals = field(clp, CLASS, "INTERVALS")?;
        let ch = &mut *clp.ch;
        let mut reference = ReferenceSequenceFileFactory::getReferenceSequenceFile(input)
            .map_err(|e| sam_error(ch, &e))?;
        let list = match intervals {
            Value::Null => None,
            Value::File(path) => Some(
                IntervalList::fromFile(path.to_string_lossy())
                    .map_err(|e| crate::helpers::hts_intervals::input_error(ch, e))?,
            ),
            _ => return Err(unmapped("INTERVALS")),
        };
        let selected = list
            .as_ref()
            .map(IntervalListReferenceSequenceMask::new)
            .transpose()
            .map_err(unmapped)?;
        let dict=reference.getSequenceDictionary().cloned().ok_or_else(||exception(ch,"java.lang.NullPointerException",
            Some("Cannot invoke \"htsjdk.samtools.SAMSequenceDictionary.getSequences()\" because the return value of \"htsjdk.samtools.reference.ReferenceSequenceFile.getSequenceDictionary()\" is null".into())))?;
        let whole = WholeGenomeReferenceSequenceMask::new(&dict);
        let mask: &dyn ReferenceSequenceMask = match &selected {
            Some(m) => m,
            None => &whole,
        };
        let mut count = 0i64;
        for record in dict.getSequences() {
            let name = record
                .getSequenceName()
                .ok_or_else(|| unmapped("reference name"))?;
            let sequence = reference
                .getSequence(name)
                .map_err(|e| sam_error(ch, &e))?
                .ok_or_else(|| unmapped("missing reference sequence"))?;
            for (i, base) in sequence.getBases().iter().enumerate() {
                if mask
                    .get(sequence.getContigIndex(), (i as i32).wrapping_add(1))
                    .map_err(unmapped)?
                    && !base.eq_ignore_ascii_case(&b'N')
                {
                    count = count.wrapping_add(1);
                }
            }
        }
        let mut out = File::create(&output).map_err(|e| interval_open_error(ch, &output, e))?;
        let text = runtime::to_string(ch, &Value::Long(count))?;
        if let Err(e) = writeln!(out, "{text}") {
            let cause = match io_exception(ch, e) {
                Fault::Thrown(t) => t,
                f => return Err(f),
            };
            let path = runtime::file_absolute_path(ch, &JavaString::of(&output))?;
            return Err(picard_exception_from(
                ch,
                &JavaString::of(&format!("Error writing to file {path}")),
                &cause,
            ));
        }
        Ok(0)
    }
}
