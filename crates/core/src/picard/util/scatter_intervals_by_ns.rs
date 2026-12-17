//! Port of `picard/util/ScatterIntervalsByNs.java` (owner: T06).

use crate::helpers::{
    hts_fastq::number,
    hts_intervals::{Progress, log, unmapped, write_intervals},
    hts_records::{exception, field, file},
    hts_records2::sam_error,
};
use crate::picard::{
    cmdline::command_line_program::{Clp, Program},
    nio::picard_hts_path::PicardHtsPath,
};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SortOrder,
    reference::ReferenceSequenceFileFactory,
    util::{Interval, IntervalList, SequenceUtil, StringUtil},
};
use rupicard_boundary::{
    channel::{Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    bytes,
    runtime::{self, Level::Info},
};

const CLASS: &str = "picard.util.ScatterIntervalsByNs";
const COLLECTION: &str =
    "picard.util.ScatterIntervalsByNs$ScatterIntervalsByNReferenceArgumentCollection";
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
) -> Result<(), Fault> {
    let name = if is_n { NS } else { BASES };
    let mut run = Interval::withStrandAndName(chr, start.wrapping_add(1), end, false, Some(name));
    if !is_n
        && let [.., left, middle] = runs.as_slice()
        && left.getName() == Some(BASES)
        && middle.getName() == Some(NS)
        && left.abuts(middle).map_err(unmapped)?
        && middle.abuts(&run).map_err(unmapped)?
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
        let ch = &mut *clp.ch;
        let mut loci = Progress::new(ch, CLASS, 10_000_000, "examined", "loci")?;
        let mut intervals = Progress::new(ch, CLASS, 10, "found", "intervals")?;
        bytes::assert_file_is_writable(ch, &JavaString::of(&output))?;
        let mut reference = ReferenceSequenceFileFactory::getReferenceSequenceFile(input)
            .map_err(|e| sam_error(ch, &e))?;
        if !reference.isIndexed() {
            return Err(exception(
                ch,
                "java.lang.IllegalStateException",
                Some("Reference file must be indexed, but no index file was found".into()),
            ));
        }
        let dict = reference.getSequenceDictionary().cloned().ok_or_else(|| {
            exception(
                ch,
                "java.lang.IllegalStateException",
                Some(
                    "Reference file must include a dictionary, but no dictionary file was found"
                        .into(),
                ),
            )
        })?;
        let mut header = SAMFileHeader::withSequenceDictionary(dict);
        header.setSortOrder(SortOrder::coordinate);
        let mut runs = Vec::new();
        for record in header.getSequenceDictionary().getSequences() {
            let chr = record
                .getSequenceName()
                .ok_or_else(|| unmapped("sequence name"))?;
            let mut seq = reference
                .getSequence(chr)
                .map_err(|e| sam_error(ch, &e))?
                .ok_or_else(|| unmapped("missing sequence"))?;
            let bases = seq.getBasesMut();
            StringUtil::toUpperCaseInPlace(bases);
            let mut is_n =
                SequenceUtil::isNoCall(*bases.first().ok_or_else(|| unmapped("empty sequence"))?);
            let mut start = 0;
            for (i, &base) in bases.iter().enumerate() {
                loci.record(ch, chr, i as i32)?;
                if is_n != SequenceUtil::isNoCall(base) {
                    add_run(&mut runs, chr, start, i as i32, is_n, limit)?;
                    start = i as i32;
                    is_n = !is_n;
                }
            }
            add_run(&mut runs, chr, start, bases.len() as i32, is_n, limit)?;
        }
        for run in &runs {
            intervals.record(
                ch,
                run.getContig().ok_or_else(|| unmapped("contig"))?,
                run.getStart(),
            )?;
        }
        let seconds = loci.elapsed(ch)?;
        let msg = runtime::format(
            ch,
            "Found %d intervals in %d loci during %s seconds",
            &[
                Value::Long(intervals.count),
                Value::Long(loci.count),
                Value::Long(seconds),
            ],
        )?;
        log(ch, CLASS, Info, &msg.to_string_lossy())?;
        let mut out = IntervalList::new(header.tryClone().map_err(unmapped)?);
        log(
            ch,
            CLASS,
            Info,
            &format!("Collecting requested type of intervals ({kind})"),
        )?;
        for run in runs {
            if kind.eq_str("BOTH") || kind.eq_str("N") == (run.getName() == Some(NS)) {
                out.add(run).map_err(unmapped)?;
            }
        }
        log(ch, CLASS, Info, "Writing Intervals.")?;
        write_intervals(ch, &out, &output)?;
        let seconds = loci.elapsed(ch)?;
        let msg = runtime::format(
            ch,
            "Execution ending. Total time %d seconds",
            &[Value::Long(seconds)],
        )?;
        log(ch, CLASS, Info, &msg.to_string_lossy())?;
        Ok(0)
    }
}
