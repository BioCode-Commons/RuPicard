//! Port of `picard/util/BedToIntervalList.java` (owner: T06).

use crate::helpers::{
    exceptions, hts_intervals::Features, lifecycle::log, progress::progress_logger,
};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files_read_before};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMFileHeader, SortOrder,
        util::{IOUtil, Interval, IntervalList, Locatable},
    },
    tribble::{
        NamedFeature,
        annotation::Strand,
        bed::{BEDCodec, BEDFeature},
    },
    variant::utils::SAMSequenceDictionaryExtractor,
};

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

#[allow(non_snake_case)]
impl BedToIntervalList {
    pub fn doWork(
        input: &str,
        output: &str,
        sd: &str,
        sort: bool,
        unique: bool,
        drop_missing: bool,
        keep: bool,
    ) -> NativeResult<()> {
        if input == "/dev/stdin" {
            return Err(exceptions::error("java.lang.IllegalArgumentException", "BedToIntervalList does not support reading from standard input - a file must be provided.").into());
        }
        check_files_read_before(&[input, sd], output)?;
        let dict = SAMSequenceDictionaryExtractor::extractDictionary(sd)?
            .ok_or("Missing sequence dictionary")?;
        let mut header = SAMFileHeader::withSequenceDictionary(dict);
        header.setSortOrder(SortOrder::coordinate);
        let mut list = IntervalList::new(header);
        let input = IOUtil::absolutePath(input)?;
        let input = input.to_str().ok_or("Invalid input name")?;
        let (_, rows) = Features::open(input, BEDCodec::new())?;
        let log = log("BedToIntervalList");
        let mut progress = progress_logger("BedToIntervalList", 1_000_000, "Processed", "records");
        let (mut missing, mut bases, mut zero) = (0i32, 0i32, 0i32);
        for row in rows {
            let row = row?;
            let seq = row.getContig().ok_or("Missing BED contig")?;
            let (start, end) = (row.getStart(), row.getEnd());
            let Some(record) = list.getHeader().getSequenceDictionary().getSequence(seq) else {
                if drop_missing {
                    log.infoLazy(|| {
                        format!("Dropping interval with missing contig: {seq}:{start}-{end}")
                    });
                    missing = missing.wrapping_add(1);
                    bases = bases.wrapping_add(end.wrapping_sub(start));
                    continue;
                }
                return Err(exceptions::picard_error(format!(
                    "Sequence '{seq}' was not found in the sequence dictionary"
                ))
                .into());
            };
            if let Some(reason) = validate(seq, start, end, record.getSequenceLength()) {
                return Err(exceptions::picard_error(reason).into());
            }
            let empty = start == end.wrapping_add(1);
            if empty && !keep {
                log.infoLazy(|| {
                    format!("Skipping writing length zero interval at {seq}:{start}-{end}.")
                });
            } else {
                list.add(Interval::withStrandAndName(
                    seq,
                    start,
                    end,
                    row.getStrand() == Strand::NEGATIVE,
                    row.getName().filter(|name| !name.is_empty()),
                ))?;
            }
            if empty {
                zero = zero.wrapping_add(1);
            }
            progress.recordPosition(Some(seq), start);
        }
        if drop_missing {
            if bases == 0 {
                log.info(["There were no missing regions."]);
            } else {
                log.warnLazy(|| {
                    format!("There were {missing} missing regions with a total of {bases} bases")
                });
            }
        }
        if !keep {
            if zero == 0 {
                log.info(["No input regions had length zero, so none were skipped."]);
            } else {
                log.infoLazy(|| format!("Skipped writing a total of {zero} entries with length zero in the input file."));
            }
        } else if zero > 0 {
            log.warnLazy(|| {
                format!(
                    "Input file had {zero} entries with length zero. Run with the KEEP_LENGTH_ZERO_INTERVALS flag set to false to remove these."
                )
            });
        }
        if sort {
            list = list.sorted()?;
        }
        if unique {
            list = list.uniqued()?;
        }
        list.writeBulk(output)?;
        log.infoLazy(|| {
            format!(
                "Wrote {} intervals spanning a total of {} bases",
                list.size(),
                list.getBaseCount()
            )
        });
        Ok(())
    }
}
#[cfg(test)]
mod tests {
    use super::validate;
    #[test]
    fn check_bed_boundaries_before_skipping_empty_rows() {
        for (start, end) in [(1, 0), (1, 10), (10, 9), (10, 10)] {
            assert_eq!(validate("t", start, end, 10), None);
        }
        for (start, end) in [(0, 0), (11, 10), (3, 1), (1, 11), (2, 0), (1, -1)] {
            assert!(validate("t", start, end, 10).is_some());
        }
    }
}
