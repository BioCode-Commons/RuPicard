//! Port of picard/util/IntervalListToBed.java.
use crate::helpers::{exceptions, hts_intervals::Features};
use crate::picard::cmdline::command_line_program::{
    NativeResult, check_files, check_files_read_before,
};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMFileHeader,
        util::{IOUtil, Interval, IntervalCodec, IntervalCoordinateComparator, SortingCollection},
    },
    tribble::IntervalList::IntervalListCodec,
};
use std::{
    io::{self, Write},
    path::PathBuf,
};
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
        if sort {
            check_files_read_before(&[input], output)?;
        } else {
            check_files(&[input], Some(output))?;
        }
        let convert = || -> NativeResult<()> {
            let (header, rows) = Features::open(input, IntervalListCodec::new())?;
            let header = header.ok_or("Interval list file must contain header.")?;
            Self::getSortedIntervals(&header, rows, sort, tmp_dirs, |iter| {
                let mut out = IOUtil::openFileForBulkWriting(output)?;
                for value in iter {
                    Self::generateOutput(&value?, &mut out, score)
                        .map_err(exceptions::runtime_io)?;
                }
                out.get_ref().check().map_err(exceptions::runtime_io)?;
                out.flush()?;
                out.get_mut().close()?;
                Ok(())
            })
        };
        convert().map_err(|error| {
            // catch (Exception e)
            match exceptions::is_instance(&*error, "java.lang.Exception") {
                true => exceptions::runtime_io(error).into(),
                false => error,
            }
        })
    }
    // Equivalence: EQP-SORT-USERS
    // The consumer runs while the spill collection and its borrowed header live.
    fn getSortedIntervals(
        header: &SAMFileHeader,
        rows: impl Iterator<Item = io::Result<Interval>>,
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
            consume(&mut rows.map(|row| row.map_err(Into::into)))
        }
    }
    fn generateOutput(i: &Interval, out: &mut impl Write, score: i32) -> io::Result<()> {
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::helpers::uncaught::describe;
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

    #[test]
    #[cfg(target_os = "linux")]
    fn a_failed_write_is_wrapped_where_java_does() {
        let input = std::env::temp_dir().join(format!("full-{}.interval_list", std::process::id()));
        let io = "java.io.IOException: No space left on device";
        let closed = format!("htsjdk.samtools.util.RuntimeIOException: {io}");
        let written =
            format!("htsjdk.samtools.util.RuntimeIOException: {closed}\nCaused by: {closed}");
        // Few lines wait for the end. The loop over many lines has its own handler.
        for (rows, expected) in [(10, &closed), (20_000, &written)] {
            let mut text = "@HD\tVN:1.6\n@SQ\tSN:1\tLN:99999\n".to_owned();
            text.extend((1..=rows).map(|start| format!("1\t{start}\t{start}\t+\tx\n")));
            std::fs::write(&input, text).unwrap();
            let input = input.to_str().unwrap();
            for sort in [true, false] {
                let done = IntervalListToBed::doWork(input, "/dev/full", sort, 5, &[]);
                let text = describe(&*done.unwrap_err());
                assert_eq!(text, format!("{expected}\nCaused by: {io}"));
            }
        }
        std::fs::remove_file(&input).unwrap();
    }

    #[test]
    fn equal_intervals_give_the_same_line() {
        let mut state = 1_u32;
        let mut next = |n: usize| {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (state >> 8) as usize % n
        };
        let folder = std::env::temp_dir();
        let file = |kind| folder.join(format!("equal-intervals-{}.{kind}", std::process::id()));
        let [input, output] = [file("interval_list"), file("bed")];
        let [input, output] = [&input, &output].map(|file| file.to_str().unwrap());
        // The dictionary is not in the order of the names.
        let contigs = ["b", "a", "c"];
        let names = ["n", "m", "N", "n1", "\u{e9}", "|", ".", "null"];
        let mut equal = 0;
        for _ in 0..30 {
            let rows: Vec<_> = (0..300)
                .map(|_| {
                    let start = 1 + next(3);
                    let strand = ["+", "-"][next(2)];
                    let name = names[next(names.len())];
                    (next(3), start, start + next(3), strand, name)
                })
                .collect();
            let mut text = "@HD\tVN:1.6\n".to_owned();
            text.extend(contigs.map(|contig| format!("@SQ\tSN:{contig}\tLN:9\n")));
            for (contig, start, end, strand, name) in &rows {
                let contig = contigs[*contig];
                text += &format!("{contig}\t{start}\t{end}\t{strand}\t{name}\n");
            }
            std::fs::write(input, text).unwrap();
            IntervalListToBed::doWork(input, output, true, 5, &[]).unwrap();
            let mut sorted = rows;
            // By the bytes, "+" is before "-", and these names have the order of UTF-16.
            sorted.sort();
            equal += sorted.windows(2).filter(|pair| pair[0] == pair[1]).count();
            let line = |(contig, start, end, strand, name): &(usize, usize, usize, &str, &str)| {
                let contig = contigs[*contig];
                format!("{contig}\t{}\t{end}\t{name}\t5\t{strand}\n", start - 1)
            };
            let expected: String = sorted.iter().map(line).collect();
            assert_eq!(std::fs::read_to_string(output).unwrap(), expected);
        }
        for file in [input, output] {
            std::fs::remove_file(file).unwrap();
        }
        assert!(equal > 1000, "{equal}");
    }
}
