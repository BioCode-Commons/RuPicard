//! Port of picard/reference/NonNFastaSize.java.
use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::{NativeResult, check_files_read_before};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use ruhtsjdk::htsjdk::samtools::{
    reference::ReferenceSequenceFileFactory,
    util::{
        IntervalList, IntervalListReferenceSequenceMask, ReferenceSequenceMask,
        WholeGenomeReferenceSequenceMask,
    },
};
use std::io::Write;
#[derive(Default)]
pub struct NonNFastaSize;
#[allow(non_snake_case)]
impl NonNFastaSize {
    // Equivalence: EQP-NON-N-COUNT
    pub fn doWork(input: &str, output: &str, intervals: Option<&str>) -> NativeResult<()> {
        check_files_read_before(&[input], output)?;
        if let Some(path) = intervals {
            check_files_read_before(&[path], output)?;
        }
        let mut reference = ReferenceSequenceFileFactory::getReferenceSequenceFile(input)?;
        let list = intervals.map(IntervalList::fromFile).transpose()?;
        let selected = list
            .as_ref()
            .map(IntervalListReferenceSequenceMask::new)
            .transpose()?;
        let dict = reference
            .getSequenceDictionary()?
            .cloned()
            .ok_or_else(|| exceptions::null(concat!(
                r#"Cannot invoke "htsjdk.samtools.SAMSequenceDictionary.getSequences()" because the "#,
                r#"return value of "htsjdk.samtools.reference.ReferenceSequenceFile.getSequenceDictionary()" is null"#
            )))?;
        let whole = WholeGenomeReferenceSequenceMask::new(&dict);
        let mask: &dyn ReferenceSequenceMask = match &selected {
            Some(m) => m,
            None => &whole,
        };
        let mut count = 0_i64;
        for record in dict.getSequences() {
            let name = record
                .getSequenceName()
                .ok_or("Reference name is missing")?;
            if selected.is_none() && reference.isIndexed() {
                // The whole-genome mask includes exactly the prefix up to the
                // dictionary length. Keep one query, including its buffer state.
                let mut offset = 0usize;
                let mut invalid_index = None;
                let found = reference.visit_sequence_chunks(name, &mut |index, bytes| {
                    if index < 0 && !bytes.is_empty() {
                        invalid_index = Some(index);
                        return;
                    }
                    let length = dict
                        .getSequenceByIndex(index)
                        .map_or(0, |entry| entry.getSequenceLength().max(0) as usize);
                    let take = bytes.len().min(length.saturating_sub(offset));
                    // Each subtotal fits in a byte, so the compiler can use
                    // narrow counters. Only widen when combining the blocks.
                    let (chunks, tail) = bytes[..take].as_chunks::<128>();
                    for chunk in chunks {
                        let n = chunk
                            .iter()
                            .map(|b| u8::from(b.eq_ignore_ascii_case(&b'N')))
                            .sum::<u8>();
                        count += 128 - i64::from(n);
                    }
                    count += tail
                        .iter()
                        .filter(|b| !b.eq_ignore_ascii_case(&b'N'))
                        .count() as i64;
                    offset += bytes.len();
                })?;
                if !found {
                    return Err(format!("Missing reference sequence {name}").into());
                }
                if let Some(index) = invalid_index {
                    whole.get(index, 1)?;
                }
                continue;
            }
            let seq = reference
                .getSequence(name)?
                .ok_or_else(|| format!("Missing reference sequence {name}"))?;
            let index = seq.getContigIndex();
            let bases = seq.getBases();
            // WholeGenomeReferenceSequenceMask accepts every positive position
            // through the dictionary length. Check the upper bound once.
            if selected.is_none() && !bases.is_empty() && whole.get(index, seq.length())? {
                count += bases
                    .iter()
                    .filter(|b| !b.eq_ignore_ascii_case(&b'N'))
                    .count() as i64;
                continue;
            }
            let mut i = 0;
            while i < bases.len() {
                let position = (i as i32).wrapping_add(1);
                if mask.get(index, position)? {
                    count += i64::from(!bases[i].eq_ignore_ascii_case(&b'N'));
                    i += 1;
                } else {
                    // Both masks are 1-based. Jump across a gap only after
                    // get has validated this contig and its interval bounds.
                    let next = mask.nextPosition(index, position)?;
                    if next < 0 {
                        break;
                    }
                    i = (next - 1) as usize;
                }
            }
        }
        let mut writer = IOUtil::openFileForBufferedWriting(output)?;
        writeln!(writer, "{count}")?;
        writer.flush()?;
        writer.get_mut().close()?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fmt::Write;

    /// SplitMix64
    struct Random(u64);
    impl Random {
        fn below(&mut self, n: usize) -> usize {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            ((z ^ (z >> 31)) % n as u64) as usize
        }
        fn pick<T: Copy>(&mut self, values: &[T]) -> T {
            values[self.below(values.len())]
        }
    }

    /// The loop of Picard, which asks the mask for every base
    fn plain(fasta: &str, intervals: Option<&str>) -> NativeResult<i64> {
        let mut reference = ReferenceSequenceFileFactory::getReferenceSequenceFile(fasta)?;
        let dictionary = reference.getSequenceDictionary()?.cloned().unwrap();
        let list = intervals.map(IntervalList::fromFile).transpose()?;
        let mask: Box<dyn ReferenceSequenceMask> = match &list {
            Some(list) => Box::new(IntervalListReferenceSequenceMask::new(list)?),
            None => Box::new(WholeGenomeReferenceSequenceMask::new(&dictionary)),
        };
        let mut count = 0;
        for record in dictionary.getSequences() {
            let sequence = reference
                .getSequence(record.getSequenceName().unwrap())?
                .unwrap();
            for (base, position) in sequence.getBases().iter().zip(1..) {
                if mask.get(sequence.getContigIndex(), position)? && !b"Nn".contains(base) {
                    count += 1;
                }
            }
        }
        Ok(count)
    }

    #[test]
    fn the_bases_of_a_contig_are_counted_like_one_by_one() {
        let folder = std::env::temp_dir().join(format!("non-n-{}", std::process::id()));
        std::fs::create_dir(&folder).unwrap();
        let [fasta, index, dictionary, list, output] =
            ["a.fa", "a.fa.fai", "a.dict", "a.interval_list", "out"]
                .map(|name| folder.join(name).to_str().unwrap().to_owned());
        let mut random = Random(1);
        let (mut failed, mut partial, mut refused) = (0, 0, 0);
        for round in 0..300 {
            let contigs: Vec<Vec<u8>> = (0..1 + random.below(4))
                .map(|_| {
                    let length = random.pick(&[0, 0, 1, 2, 5, 30, 61, 90]);
                    let bases = random.pick(&[&b"ACGT"[..], b"ACGTNn", b"acgtNRy", b"Nn"]);
                    (0..length).map(|_| random.pick(bases)).collect()
                })
                .collect();
            let (mut text, mut lines, mut sequences) =
                (String::new(), String::new(), "@HD\tVN:1.6\n".to_owned());
            for (i, bases) in contigs.iter().enumerate() {
                writeln!(text, ">c{i}").unwrap();
                let length = bases.len();
                writeln!(lines, "c{i}\t{length}\t{}\t60\t61", text.len()).unwrap();
                writeln!(sequences, "@SQ\tSN:c{i}\tLN:{length}").unwrap();
                for line in bases.chunks(60) {
                    writeln!(text, "{}", std::str::from_utf8(line).unwrap()).unwrap();
                }
            }
            std::fs::write(&fasta, text).unwrap();
            std::fs::write(&index, lines).unwrap();
            std::fs::write(&dictionary, sequences).unwrap();

            // The intervals have a dictionary of their own, sometimes with too few contigs.
            let known = contigs.len() - usize::from(random.below(8) == 0);
            let mut text = "@HD\tVN:1.6\n".to_owned();
            (0..known).for_each(|i| writeln!(text, "@SQ\tSN:c{i}\tLN:{}", i32::MAX).unwrap());
            let mut chosen = vec![[false; 101]; contigs.len()];
            for _ in 0..if known == 0 { 0 } else { random.below(7) } {
                let contig = random.below(known);
                let start = 1 + random.below(98);
                let end = (start + random.below(20)).min(100);
                // The list fails if an interval reaches the last position of an `int`.
                let last = random.below(20) == 0;
                let shown = if last { i32::MAX as usize } else { end };
                writeln!(text, "c{contig}\t{start}\t{shown}\t+\ta").unwrap();
                chosen[contig][start..=end].fill(true);
            }
            std::fs::write(&list, text).unwrap();

            for intervals in [None, Some(list.as_str())] {
                let expected = plain(&fasta, intervals).map_err(|error| error.to_string());
                let found = NonNFastaSize::doWork(&fasta, &output, intervals);
                let found = found.map_err(|error| error.to_string()).map(|()| {
                    let text = std::fs::read_to_string(&output).unwrap();
                    text.trim_end().parse::<i64>().unwrap()
                });
                assert_eq!(found, expected, "round {round}, {intervals:?}");
                let Ok(found) = found else {
                    failed += 1;
                    continue;
                };
                let counted = contigs.iter().zip(&chosen).flat_map(|(bases, chosen)| {
                    let bases = bases.iter().zip(&chosen[1..]);
                    bases.filter(|&(_, &chosen)| intervals.is_none() || chosen)
                });
                let bases = counted.clone().count();
                let count = counted.filter(|(base, _)| !b"Nn".contains(base)).count();
                assert_eq!(found, count as i64, "round {round}, {intervals:?}");
                partial += usize::from(count < bases && intervals.is_some());
                refused += usize::from(intervals.is_some() && bases == 0);
            }
        }
        std::fs::remove_dir_all(folder).unwrap();
        assert!(
            failed > 10 && partial > 30 && refused > 30,
            "{failed} {partial} {refused}"
        );
    }

    /// Contigs that fill the blocks of the count, and some that come in more than one piece
    #[test]
    fn a_long_contig_is_counted_like_one_by_one() {
        let folder = std::env::temp_dir().join(format!("non-n-long-{}", std::process::id()));
        std::fs::create_dir(&folder).unwrap();
        let [fasta, index, dictionary, output] =
            ["a.fa", "a.fa.fai", "a.dict", "out"].map(|name| {
                let path = folder.join(name);
                path.to_str().unwrap().to_owned()
            });
        let mut random = Random(2);
        let mut lengths = vec![127, 128, 129, 256, 384, 1000];
        lengths.extend([131_071, 131_072, 131_073, 300_000]);
        for round in 0..8 {
            let (mut text, mut lines, mut sequences) =
                (String::new(), String::new(), "@HD\tVN:1.6\n".to_owned());
            let mut count = 0;
            for (i, &length) in lengths.iter().enumerate() {
                // Runs of one kind, so that some blocks have nothing but N
                let mut bases = Vec::with_capacity(length);
                while bases.len() < length {
                    let kind = random.pick(&[&b"N"[..], b"n", b"ACGT", b"acgtNnRy"]);
                    let end = length.min(bases.len() + 1 + random.below(700));
                    bases.resize_with(end, || random.pick(kind));
                }
                count += bases.iter().filter(|base| !b"Nn".contains(base)).count() as i64;
                writeln!(text, ">c{i}").unwrap();
                writeln!(lines, "c{i}\t{length}\t{}\t60\t61", text.len()).unwrap();
                writeln!(sequences, "@SQ\tSN:c{i}\tLN:{length}").unwrap();
                for line in bases.chunks(60) {
                    writeln!(text, "{}", std::str::from_utf8(line).unwrap()).unwrap();
                }
            }
            std::fs::write(&fasta, text).unwrap();
            std::fs::write(&index, lines).unwrap();
            std::fs::write(&dictionary, sequences).unwrap();
            NonNFastaSize::doWork(&fasta, &output, None).unwrap();
            let found = std::fs::read_to_string(&output).unwrap();
            assert_eq!(found, format!("{count}\n"), "round {round}");
            assert_eq!(plain(&fasta, None).unwrap(), count, "round {round}");
        }
        std::fs::remove_dir_all(folder).unwrap();
    }
}
