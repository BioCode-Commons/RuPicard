//! Port of picard/util/IntervalListToBed.java.
use crate::helpers::{
    hts_fastq::{flag, number},
    hts_intervals::open_features,
    hts_records::paths,
};
use crate::picard::cmdline::command_line_program::{Clp, NativeResult, Program, check_files};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMFileHeader,
        util::{IOUtil, Interval, IntervalCodec, IntervalCoordinateComparator, SortingCollection},
    },
    tribble::{
        AsciiFeatureCodec,
        IntervalList::IntervalListCodec,
        readers::{LineIteratorImpl, SynchronousLineReader},
    },
};
use rupicard_boundary::channel::{Fault, Transport};
use std::{io::Write, path::PathBuf};
const CLASS: &str = "picard.util.IntervalListToBed";
#[derive(Default)]
pub struct IntervalListToBed;
#[allow(non_snake_case)]
impl IntervalListToBed {
    pub fn doWork(
        input: &str,
        output: &str,
        sort: bool,
        score: i32,
        tmp_dirs: &[PathBuf],
    ) -> NativeResult<()> {
        check_files(&[input], Some(output))?;
        let mut lines = LineIteratorImpl::new(SynchronousLineReader::new(open_features(input)?));
        let mut codec = IntervalListCodec::new();
        let header = codec
            .readActualHeader(&mut lines)?
            .ok_or("Interval list file must contain header.")?;
        let rows = lines.filter_map(|l| l.and_then(|l| codec.decode(&l)).transpose());
        Self::getSortedIntervals(&header, rows, sort, tmp_dirs, |iter| {
            let mut out = IOUtil::openFileForBufferedWriting(output)?;
            for value in iter {
                Self::generateOutput(&value?, &mut out, score)?;
            }
            out.flush()?;
            out.get_mut().close()?;
            Ok(())
        })
    }
    // The consumer runs while the spill collection and its borrowed header live.
    fn getSortedIntervals(
        header: &SAMFileHeader,
        mut rows: impl Iterator<Item = std::io::Result<Interval>>,
        sort: bool,
        tmp_dirs: &[PathBuf],
        consume: impl FnOnce(&mut dyn Iterator<Item = NativeResult<Interval>>) -> NativeResult<()>,
    ) -> NativeResult<()> {
        if sort {
            let cmp = IntervalCoordinateComparator::fromHeader(header);
            let temp = [std::env::temp_dir()];
            let mut sorted = SortingCollection::newInstanceFromPaths(
                IntervalCodec::new(header.getSequenceDictionary()),
                |a, b| cmp.compare(a, b),
                500_000,
                if tmp_dirs.is_empty() {
                    &temp[..]
                } else {
                    tmp_dirs
                },
            )?;
            for row in rows {
                sorted.add(row?)?;
            }
            let mut iter = sorted.iterator()?.map(|r| r.map_err(Into::into));
            consume(&mut iter)
        } else {
            let mut pending = rows.next().transpose()?;
            let mut iter = std::iter::from_fn(move || {
                let current = pending.take()?;
                match rows.next().transpose() {
                    Ok(next) => {
                        pending = next;
                        Some(Ok(current))
                    }
                    Err(e) => Some(Err(e.into())),
                }
            });
            consume(&mut iter)
        }
    }
    fn generateOutput(i: &Interval, out: &mut impl Write, score: i32) -> std::io::Result<()> {
        let strand = if i.isNegativeStrand() { "-" } else { "+" };
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{score}\t{strand}",
            i.getContig().unwrap_or("null"),
            i.getStart().wrapping_sub(1),
            i.getEnd(),
            i.getName().unwrap_or("null")
        )
    }
}
impl<T: Transport> Program<T> for IntervalListToBed {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let (input, output) = paths(clp, CLASS)?;
        let sort = flag(clp, CLASS, "SORT")?;
        let score = number(clp, CLASS, "SCORE")?.unwrap_or(500);
        let tmp: Vec<_> = clp
            .tmp_dir
            .iter()
            .map(|p| PathBuf::from(p.to_string_lossy()))
            .collect();
        Self::doWork(&input, &output, sort, score, &tmp)
            .map(|_| 0)
            .map_err(|e| Fault::InvalidInput(e.to_string()))
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn reverse_strand_and_unnamed_interval() {
        let mut buf = Vec::new();
        IntervalListToBed::generateOutput(
            &Interval::withStrandAndName("t", 1, 0, true, None),
            &mut buf,
            -1,
        )
        .unwrap();
        assert_eq!(buf, b"t\t0\t0\tnull\t-1\t-\n");
    }
}
