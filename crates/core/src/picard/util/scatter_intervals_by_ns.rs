//! Port of `picard/util/ScatterIntervalsByNs.java` (owner: T06).

use crate::helpers::{
    exceptions,
    lifecycle::log,
    progress::{RecordForms, progress_logger},
};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files_read_before};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SortOrder,
    reference::ReferenceSequenceFileFactory,
    util::{IOUtil, Interval, IntervalList, ProgressLogger, SequenceUtil},
};
const BASES: &str = "ACGTmer";
const NS: &str = "Nmer";
#[derive(Default)]
pub struct ScatterIntervalsByNs;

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
        check_files_read_before(&[input], output)?;
        let mut reference =
            ReferenceSequenceFileFactory::getReferenceSequenceFile(IOUtil::absolutePath(input)?)?;
        if !reference.isIndexed() {
            return Err(exceptions::error(
                "java.lang.IllegalStateException",
                "Reference file must be indexed, but no index file was found",
            )
            .into());
        }
        if reference.getSequenceDictionary()?.is_none() {
            return Err(exceptions::error(
                "java.lang.IllegalStateException",
                "Reference file must include a dictionary, but no dictionary file was found",
            )
            .into());
        }
        let log = log("ScatterIntervalsByNs");
        let mut loci = progress_logger("ScatterIntervalsByNs", 10_000_000, "examined", "loci");
        let mut found = progress_logger("ScatterIntervalsByNs", 10, "found", "intervals");
        let intervals = Self::segregateReference(reference.as_mut(), limit, &mut loci, &mut found)?;
        log.infoLazy(|| {
            format!(
                "Found {} intervals in {} loci during {} seconds",
                found.getCount(),
                loci.getCount(),
                loci.getElapsedSeconds()
            )
        });
        let mut out = IntervalList::new(intervals.getHeader().tryClone()?);
        log.infoLazy(|| format!("Collecting requested type of intervals ({kind})"));
        for run in intervals.iterator() {
            if category.accepts(run.getName().unwrap_or("")) {
                out.add(run.clone())?;
            }
        }
        log.info(["Writing Intervals."]);
        out.writeBulk(output)?;
        log.infoLazy(|| {
            format!(
                "Execution ending. Total time {} seconds",
                loci.getElapsedSeconds()
            )
        });
        Ok(())
    }
    // Equivalence: EQP-N-RUNS
    fn segregateReference(
        reference: &mut dyn ruhtsjdk::htsjdk::samtools::reference::ReferenceSequenceFile,
        limit: i32,
        loci: &mut ProgressLogger,
        found: &mut ProgressLogger,
    ) -> NativeResult<IntervalList> {
        let dict = reference.getSequenceDictionary()?.cloned().ok_or_else(|| {
            exceptions::error(
                "java.lang.IllegalStateException",
                "Reference file must include a dictionary, but no dictionary file was found",
            )
        })?;
        let mut header = SAMFileHeader::withSequenceDictionary(dict);
        header.setSortOrder(SortOrder::coordinate);
        let mut runs = Vec::new();
        for record in header.getSequenceDictionary().getSequences() {
            let chr = record.getSequenceName().ok_or("sequence name")?;
            // The first base of each run but the first. The number of N in 64 bases shows whether one
            // of them can be there. Upper case makes no difference to them.
            let mut starts = Vec::new();
            let (mut first, mut last) = (false, false);
            let mut length = 0;
            let found = reference.visit_sequence_chunks(chr, &mut |_, bases| {
                if length == 0 && !bases.is_empty() {
                    first = SequenceUtil::isNoCall(bases[0]);
                    last = first;
                }
                for part in bases.chunks(64) {
                    let count = part
                        .iter()
                        .map(|&base| u8::from(SequenceUtil::isNoCall(base)));
                    if usize::from(count.sum::<u8>()) != if last { part.len() } else { 0 } {
                        for (i, &base) in part.iter().enumerate() {
                            if last != SequenceUtil::isNoCall(base) {
                                starts.push((length + i) as i32);
                                last = !last;
                            }
                        }
                    }
                    length += part.len();
                }
            })?;
            if !found {
                return Err("missing sequence".into());
            }
            if length == 0 {
                return Err(exceptions::bounds(0, 0).into());
            }
            loci.recordRun(chr, 0, length as i32);
            let (mut start, mut is_n) = (0, first);
            for end in starts.into_iter().chain([length as i32]) {
                add_run(&mut runs, chr, start, end, is_n, limit)?;
                start = end;
                is_n = !is_n;
            }
        }
        let mut out = IntervalList::new(header);
        for run in runs {
            found.recordPosition(run.getContig(), run.getStart());
            out.add(run)?;
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::samtools::{SAMSequenceDictionary, SAMSequenceRecord};
    use std::fs;

    /// The runs of these sequences, as text.
    fn runs(name: &str, sequences: &[&[u8]], limit: i32) -> NativeResult<Vec<String>> {
        let root = std::env::temp_dir().join(format!("scatter-{name}-{}", std::process::id()));
        fs::create_dir(&root)?;
        let path = root.join("r.fa");
        let (mut fasta, mut index) = (Vec::new(), String::new());
        let mut dictionary = SAMSequenceDictionary::new();
        for (i, bases) in sequences.iter().enumerate() {
            fasta.extend(format!(">s{i}\n").into_bytes());
            let n = bases.len();
            index += &format!(
                "s{i}\t{n}\t{}\t{}\t{}\n",
                fasta.len(),
                n.max(1),
                n.max(1) + 1
            );
            fasta.extend_from_slice(bases);
            fasta.push(b'\n');
            dictionary.addSequence(SAMSequenceRecord::new(&format!("s{i}"), n as i32)?)?;
        }
        fs::write(&path, fasta)?;
        fs::write(root.join("r.fa.fai"), index)?;
        let header = SAMFileHeader::withSequenceDictionary(dictionary);
        IntervalList::new(header).write(root.join("r.dict"))?;
        let mut reference = ReferenceSequenceFileFactory::getReferenceSequenceFile(&path)?;
        let mut loci = progress_logger("ScatterIntervalsByNs", 10_000_000, "examined", "loci");
        let mut found = progress_logger("ScatterIntervalsByNs", 10_000, "found", "intervals");
        let result = ScatterIntervalsByNs::segregateReference(
            reference.as_mut(),
            limit,
            &mut loci,
            &mut found,
        );
        fs::remove_dir_all(root)?;
        let text = |run: &Interval| {
            let (chr, name) = (run.getContig().unwrap(), run.getName().unwrap());
            format!("{chr}:{}-{} {name}", run.getStart(), run.getEnd())
        };
        Ok(result?.iterator().map(text).collect())
    }

    #[test]
    fn an_empty_sequence_fails_at_its_first_base() {
        let error = runs("empty", &[b"ACGT", b""], 1).unwrap_err();
        assert_eq!(
            exceptions::of(&*error).to_string(),
            "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0"
        );
    }

    #[test]
    fn a_run_ends_where_the_predicate_changes() -> NativeResult<()> {
        // Every pair of two printable bytes, at each place of a word of eight.
        let printable = || (b'!'..=b'~').filter(|&b| b != b'>');
        let mut bases = b"A".to_vec();
        for a in printable() {
            for b in printable() {
                bases.extend_from_slice(&[a, b]);
                bases.extend_from_slice(&b"nN.ACGT"[..usize::from(a ^ b) % 8 % 7]);
            }
        }
        for n in 60..70 {
            bases.extend(b"ANA".iter().flat_map(|&base| vec![base; n]));
        }
        let mut expected = Vec::new();
        let mut start = 0;
        for end in 1..=bases.len() {
            let is_n = SequenceUtil::isNoCall(bases[start]);
            if bases
                .get(end)
                .is_none_or(|&b| SequenceUtil::isNoCall(b) != is_n)
            {
                let name = if is_n { NS } else { BASES };
                expected.push(format!("s0:{}-{end} {name}", start + 1));
                start = end;
            }
        }
        assert!(expected.len() > 1000);
        assert_eq!(runs("pairs", &[&bases], 0)?, expected);
        Ok(())
    }
}
