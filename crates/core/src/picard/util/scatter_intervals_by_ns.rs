//! Port of `picard/util/ScatterIntervalsByNs.java` (owner: T06).

use crate::helpers::{
    hts_fastq::number,
    hts_intervals::unmapped,
    hts_records::{field, file},
};
use crate::picard::{
    cmdline::command_line_program::{Clp, NativeResult, Program, check_files},
    nio::picard_hts_path::PicardHtsPath,
};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SortOrder,
    reference::ReferenceSequenceFileFactory,
    util::{Interval, IntervalList, SequenceUtil},
};
use rupicard_boundary::{
    channel::{Fault, Transport},
    value::Value,
};
const CLASS: &str = "picard.util.ScatterIntervalsByNs";
const COLLECTION: &str =
    "picard.util.ScatterIntervalsByNs$ScatterIntervalsByNReferenceArgumentCollection";
const BASES: &str = "ACGTmer";
const NS: &str = "Nmer";
#[derive(Default)]
pub struct ScatterIntervalsByNs;

// Keep one high bit per byte. Adding two low seven-bit values cannot
// carry into the next lane, including for bytes outside ASCII.
fn run_changes(bases: [u8; 8], previous: bool) -> u64 {
    const LO: u64 = 0x7f7f_7f7f_7f7f_7f7f;
    fn equal_zero(x: u64) -> u64 {
        !(((x & LO) + LO) | x | LO)
    }
    let word = u64::from_le_bytes(bases);
    let n = equal_zero((word | u64::from_le_bytes([0x20; 8])) ^ u64::from_le_bytes([b'n'; 8]));
    let dots = equal_zero(word ^ u64::from_le_bytes([b'.'; 8]));
    let mask = n | dots;
    mask ^ ((mask << 8) | ((previous as u64) << 7))
}

// Merge only complete, interior N runs. Folding the last trio also
// handles repeated merges and never bridges two chromosomes.
fn add_run(
    runs: &mut Vec<Interval>,
    chr: &str,
    start: i32,
    end: i32,
    is_n: bool,
    limit: i32,
) -> NativeResult<()> {
    let name = if is_n { NS } else { BASES };
    let mut run = Interval::withStrandAndName(chr, start.wrapping_add(1), end, false, Some(name));
    if !is_n
        && let [.., left, middle] = runs.as_slice()
        && left.getName() == Some(BASES)
        && middle.getName() == Some(NS)
        && left.abuts(middle)?
        && middle.abuts(&run)?
        && middle.length() <= limit
    {
        run = Interval::withStrandAndName(chr, left.getStart(), end, false, Some(BASES));
        runs.truncate(runs.len() - 2);
    }
    runs.push(run);
    Ok(())
}

impl<T: Transport> Program<T> for ScatterIntervalsByNs {
    fn reference_hts_path(&mut self, clp: &mut Clp<'_, T>) -> Result<Option<PicardHtsPath>, Fault> {
        clp.file_reference_hts_path(COLLECTION, "REFERENCE")
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = clp
            .reference_sequence
            .as_ref()
            .ok_or_else(|| unmapped("REFERENCE"))?
            .to_string_lossy();
        let output = file(clp, CLASS, "OUTPUT")?;
        let limit = number(clp, CLASS, "MAX_TO_MERGE")?.ok_or_else(|| unmapped("MAX_TO_MERGE"))?;
        let Value::Enum { name: kind, .. } = field(clp, CLASS, "OUTPUT_TYPE")? else {
            return Err(unmapped("OUTPUT_TYPE"));
        };
        let kind = kind.to_string_lossy();
        Self::doWork(&input, &output, &kind, limit)
            .map(|_| 0)
            .map_err(|e| Fault::InvalidInput(e.to_string()))
    }
}
struct OutputType {
    accepted_types: &'static [&'static str],
}
impl OutputType {
    fn new(accepted_types: &'static [&'static str]) -> Self {
        Self { accepted_types }
    }
    fn accepts(&self, name: &str) -> bool {
        self.accepted_types.contains(&name)
    }
}
struct ScatterIntervalsByNReferenceArgumentCollection<'a> {
    reference: &'a str,
}
#[allow(non_snake_case)]
impl<'a> ScatterIntervalsByNReferenceArgumentCollection<'a> {
    fn getReferenceFile(&self) -> &'a str {
        self.reference
    }
}
#[allow(non_snake_case)]
impl ScatterIntervalsByNs {
    fn makeReferenceArgumentCollection(
        reference: &str,
    ) -> ScatterIntervalsByNReferenceArgumentCollection<'_> {
        ScatterIntervalsByNReferenceArgumentCollection { reference }
    }
    pub fn doWork(input: &str, output: &str, kind: &str, limit: i32) -> NativeResult<()> {
        let category = match kind {
            "BOTH" => OutputType::new(&[NS, BASES]),
            "ACGT" => OutputType::new(&[BASES]),
            "N" => OutputType::new(&[NS]),
            _ => return Err("Expected N, ACGT, or BOTH".into()),
        };
        let arguments = Self::makeReferenceArgumentCollection(input);
        let input = arguments.getReferenceFile();
        check_files(&[input], Some(output))?;
        let mut reference = ReferenceSequenceFileFactory::getReferenceSequenceFile(input)?;
        if !reference.isIndexed() {
            return Err("Reference file must be indexed, but no index file was found".into());
        }
        if reference.getSequenceDictionary().is_none() {
            return Err(
                "Reference file must include a dictionary, but no dictionary file was found".into(),
            );
        }
        let intervals = Self::segregateReference(reference.as_mut(), limit)?;
        let mut out = IntervalList::new(intervals.getHeader().tryClone()?);
        for run in intervals.iterator() {
            if category.accepts(run.getName().unwrap_or("")) {
                out.add(run.clone())?;
            }
        }
        out.write(output)?;
        Ok(())
    }
    fn segregateReference(
        reference: &mut dyn ruhtsjdk::htsjdk::samtools::reference::ReferenceSequenceFile,
        limit: i32,
    ) -> NativeResult<IntervalList> {
        let dict = reference
            .getSequenceDictionary()
            .cloned()
            .ok_or("Reference file must include a dictionary, but no dictionary file was found")?;
        let mut header = SAMFileHeader::withSequenceDictionary(dict);
        header.setSortOrder(SortOrder::coordinate);
        let mut runs = Vec::new();
        for record in header.getSequenceDictionary().getSequences() {
            let chr = record.getSequenceName().ok_or("sequence name")?;
            let mut start = 0;
            let mut offset = 0;
            let mut is_n = false;
            let mut status = Ok(());
            // Carry the current run across read boundaries. isNoCall accepts
            // both cases of N and a dot, so uppercasing the bytes is redundant.
            let found = reference.visit_sequence_chunks(chr, &mut |_, bases| {
                if status.is_err() || bases.is_empty() {
                    return;
                }
                if offset == 0 {
                    is_n = SequenceUtil::isNoCall(bases[0]);
                }
                let (words, tail) = bases.as_chunks::<8>();
                for (j, &word) in words.iter().enumerate() {
                    let mut changes = run_changes(word, is_n);
                    while changes != 0 {
                        let i = 8 * j + changes.trailing_zeros() as usize / 8;
                        let end = offset + i as i32;
                        if let Err(e) = add_run(&mut runs, chr, start, end, is_n, limit) {
                            status = Err(e);
                            return;
                        }
                        start = end;
                        is_n = !is_n;
                        changes &= changes - 1;
                    }
                }
                for (i, &base) in tail.iter().enumerate() {
                    if is_n != SequenceUtil::isNoCall(base) {
                        let end = offset + (words.len() * 8 + i) as i32;
                        if let Err(e) = add_run(&mut runs, chr, start, end, is_n, limit) {
                            status = Err(e);
                            return;
                        }
                        start = end;
                        is_n = !is_n;
                    }
                }
                offset += bases.len() as i32;
            })?;
            // As in getSequence, a read error takes precedence over an error
            // while constructing the intervals. No output is written yet.
            if !found {
                return Err("missing sequence".into());
            }
            status?;
            if offset == 0 {
                return Err("empty sequence".into());
            }
            add_run(&mut runs, chr, start, offset, is_n, limit)?;
        }
        let mut out = IntervalList::new(header);
        for run in runs {
            out.add(run)?;
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn transitions_match_the_scalar_predicate_for_adjacent_bytes() {
        for i in 0..7 {
            for value in 0..=u16::MAX {
                let mut word = *b"Nn.A\x80n.\0";
                word[i..i + 2].copy_from_slice(&value.to_le_bytes());
                for previous in [false, true] {
                    let mut prior = previous;
                    let mut expected = 0;
                    for (j, b) in word.iter().copied().enumerate() {
                        let current = SequenceUtil::isNoCall(b);
                        if current != prior {
                            expected |= 0x80_u64 << (8 * j);
                        }
                        prior = current;
                    }
                    assert_eq!(run_changes(word, previous), expected);
                }
            }
        }
    }
}
