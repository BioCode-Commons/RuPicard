//! Port of `picard/util/BedToIntervalList.java` (owner: T06).

use crate::helpers::{
    hts_fastq::flag,
    hts_intervals::open_features,
    hts_records::{file, paths},
};
use crate::picard::cmdline::command_line_program::{Clp, NativeResult, Program, check_files};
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
use rupicard_boundary::channel::{Fault, Transport};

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
        Self::doWork(&input, &output, &sd, sort, unique, drop_missing, keep)
            .map(|_| 0)
            .map_err(|e| Fault::InvalidInput(e.to_string()))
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
            return Err("BedToIntervalList does not support reading from standard input - a file must be provided.".into());
        }
        check_files(&[input, sd], Some(output))?;
        let dict = SAMSequenceDictionaryExtractor::extractDictionary(sd)?
            .ok_or("Missing sequence dictionary")?;
        let mut header = SAMFileHeader::withSequenceDictionary(dict);
        header.setSortOrder(SortOrder::coordinate);
        let mut list = IntervalList::new(header);
        let codec = BEDCodec::new();
        let lines = LineIteratorImpl::new(SynchronousLineReader::new(open_features(input)?));
        let mut rows = lines.filter_map(|l| l.and_then(|l| codec.decode(&l)).transpose());
        // Tribble advances the iterator before returning its current row.
        let mut pending = rows.next().transpose()?;
        while let Some(row) = pending {
            pending = rows.next().transpose()?;
            let seq = row.getContig().ok_or("Missing BED contig")?;
            let (start, end) = (row.getStart(), row.getEnd());
            let Some(record) = list.getHeader().getSequenceDictionary().getSequence(seq) else {
                if drop_missing {
                    continue;
                }
                return Err(
                    format!("Sequence '{seq}' was not found in the sequence dictionary").into(),
                );
            };
            if let Some(reason) = validate(seq, start, end, record.getSequenceLength()) {
                return Err(reason.into());
            }
            if keep || start != end.wrapping_add(1) {
                list.add(Interval::withStrandAndName(
                    seq,
                    start,
                    end,
                    row.getStrand() == Strand::NEGATIVE,
                    row.getName().filter(|name| !name.is_empty()),
                ))?;
            }
        }
        if sort {
            list = list.sorted()?;
        }
        if unique {
            list = list.uniqued()?;
        }
        list.write(output)?;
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
