//! Port of picard/reference/NonNFastaSize.java.
use crate::helpers::hts_records::{field, paths};
use crate::picard::cmdline::command_line_program::{Clp, NativeResult, Program, check_files};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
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
};
use std::io::Write;
const CLASS: &str = "picard.reference.NonNFastaSize";
#[derive(Default)]
pub struct NonNFastaSize;
#[allow(non_snake_case)]
impl NonNFastaSize {
    pub fn doWork(input: &str, output: &str, intervals: Option<&str>) -> NativeResult<()> {
        check_files(&[input], Some(output))?;
        if let Some(path) = intervals {
            check_files(&[path], Some(output))?;
        }
        let mut reference = ReferenceSequenceFileFactory::getReferenceSequenceFile(input)?;
        let list = intervals.map(IntervalList::fromFile).transpose()?;
        let selected = list
            .as_ref()
            .map(IntervalListReferenceSequenceMask::new)
            .transpose()?;
        let dict = reference
            .getSequenceDictionary()
            .cloned()
            .ok_or("Reference sequence dictionary is missing")?;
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
impl<T: Transport> Program<T> for NonNFastaSize {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let (input, output) = paths(clp, CLASS)?;
        let intervals = match field(clp, CLASS, "INTERVALS")? {
            Value::Null => None,
            Value::File(f) => Some(f.to_string_lossy()),
            _ => return Err(Fault::InvalidInput("Invalid INTERVALS".into())),
        };
        Self::doWork(&input, &output, intervals.as_deref())
            .map(|_| 0)
            .map_err(|e| Fault::InvalidInput(e.to_string()))
    }
}
