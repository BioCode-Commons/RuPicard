//! Port of `picard/util/BedToIntervalList.java` (owner: T06).

use crate::helpers::{
    hts_fastq::flag,
    hts_intervals::{Progress, log, unmapped, write_intervals},
    hts_records::{file, paths},
};
use crate::picard::{
    cmdline::command_line_program::{Clp, Program},
    picard_exception::picard_exception,
};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMFileHeader, SortOrder,
        util::{Interval, IntervalList, Locatable},
    },
    tribble::{
        NamedFeature,
        annotation::Strand,
        bed::{BEDCodec, BEDFeature},
        readers::{LineIteratorImpl, SynchronousLineReader},
    },
    variant::utils::SAMSequenceDictionaryExtractor,
};
use rupicard_boundary::{
    channel::{Fault, Transport},
    wire::JavaString,
};
use rupicard_spi::runtime::Level::{Info, Warning};
use std::fs::File;

const CLASS: &str = "picard.util.BedToIntervalList";
#[derive(Default)]
pub struct BedToIntervalList;

fn validate(seq: &str, start: i32, end: i32, len: i32) -> Option<String> {
    if start < 1 {
        Some(format!(
            "Start on sequence '{seq}' was less than one: {start}"
        ))
    } else if len < start {
        Some(format!(
            "Start on sequence '{seq}' was past the end: {len} < {start}"
        ))
    } else if end < 0 || end == 0 && start != 1 {
        Some(format!("End on sequence '{seq}' was less than one: {end}"))
    } else if len < end {
        Some(format!(
            "End on sequence '{seq}' was past the end: {len} < {end}"
        ))
    } else if end < start - 1 {
        Some(format!(
            "On sequence '{seq}', end < start-1: {end} <= {start}"
        ))
    } else {
        None
    }
}

impl<T: Transport> Program<T> for BedToIntervalList {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let sd = file(clp, CLASS, "SEQUENCE_DICTIONARY")?;
        let (input, output) = paths(clp, CLASS)?;
        let drop_missing = flag(clp, CLASS, "DROP_MISSING_CONTIGS")?;
        let keep = flag(clp, CLASS, "KEEP_LENGTH_ZERO_INTERVALS")?;
        let sort = flag(clp, CLASS, "SORT")?;
        let unique = flag(clp, CLASS, "UNIQUE")?;
        let ch = &mut *clp.ch;
        let dict = SAMSequenceDictionaryExtractor::extractDictionary(&sd)
            .map_err(|e| crate::helpers::hts_intervals::input_error(ch, e))?
            .ok_or_else(|| unmapped("missing dictionary"))?;
        let mut header = SAMFileHeader::withSequenceDictionary(dict);
        header.setSortOrder(SortOrder::coordinate);
        let mut list = IntervalList::new(header);
        let (mut missing, mut region, mut zero) = (0i32, 0i32, 0i32);
        {
            let codec = BEDCodec::new();
            let lines = LineIteratorImpl::new(SynchronousLineReader::new(
                File::open(input).map_err(unmapped)?,
            ));
            let mut rows = lines.filter_map(|l| l.and_then(|l| codec.decode(&l)).transpose());
            let mut pending = rows.next().transpose().map_err(unmapped)?;
            let mut progress = Progress::new(ch, CLASS, 1_000_000, "Processed", "records")?;
            while let Some(row) = pending {
                pending = rows.next().transpose().map_err(unmapped)?;
                let seq = row.getContig().ok_or_else(|| unmapped("null contig"))?;
                let (start, end) = (row.getStart(), row.getEnd());
                let Some(record) = list.getHeader().getSequenceDictionary().getSequence(seq) else {
                    if !drop_missing {
                        return Err(picard_exception(
                            ch,
                            &JavaString::of(&format!(
                                "Sequence '{seq}' was not found in the sequence dictionary"
                            )),
                        ));
                    }
                    log(
                        ch,
                        CLASS,
                        Info,
                        &format!("Dropping interval with missing contig: {seq}:{start}-{end}"),
                    )?;
                    missing = missing.wrapping_add(1);
                    region = region.wrapping_add(end.wrapping_sub(start));
                    continue;
                };
                if let Some(message) = validate(seq, start, end, record.getSequenceLength()) {
                    return Err(picard_exception(ch, &JavaString::of(&message)));
                }
                let empty = start == end.wrapping_add(1);
                if empty && !keep {
                    log(
                        ch,
                        CLASS,
                        Info,
                        &format!("Skipping writing length zero interval at {seq}:{start}-{end}."),
                    )?;
                } else {
                    list.add(Interval::withStrandAndName(
                        seq,
                        start,
                        end,
                        row.getStrand() == Strand::NEGATIVE,
                        row.getName().filter(|n| !n.is_empty()),
                    ))
                    .map_err(unmapped)?;
                }
                if empty {
                    zero = zero.wrapping_add(1);
                }
                progress.record(ch, seq, start)?;
            }
        }
        if drop_missing {
            if region == 0 {
                log(ch, CLASS, Info, "There were no missing regions.")?;
            } else {
                log(
                    ch,
                    CLASS,
                    Warning,
                    &format!("There were {missing} missing regions with a total of {region} bases"),
                )?;
            }
        }
        if !keep {
            if zero == 0 {
                log(
                    ch,
                    CLASS,
                    Info,
                    "No input regions had length zero, so none were skipped.",
                )?;
            } else {
                log(
                    ch,
                    CLASS,
                    Info,
                    &format!(
                        "Skipped writing a total of {zero} entries with length zero in the input file."
                    ),
                )?;
            }
        } else if zero > 0 {
            log(
                ch,
                CLASS,
                Warning,
                &format!(
                    "Input file had {zero} entries with length zero. Run with the KEEP_LENGTH_ZERO_INTERVALS flag set to false to remove these."
                ),
            )?;
        }
        if sort {
            list = list.sorted().map_err(unmapped)?;
        }
        if unique {
            list = list.uniqued().map_err(unmapped)?;
        }
        write_intervals(ch, &list, &output)?;
        log(
            ch,
            CLASS,
            Info,
            &format!(
                "Wrote {} intervals spanning a total of {} bases",
                list.size(),
                list.getBaseCount()
            ),
        )?;
        Ok(0)
    }
}
