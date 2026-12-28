//! Rewrite reference indices against a target sequence dictionary.
use crate::helpers::hts_records::AlignmentIo;
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMFileHeader, SAMFileWriter, SAMRecord, SAMSequenceDictionary, SAMTag, SamReadIterator,
        SamReader,
    },
    variant::utils::SAMSequenceDictionaryExtractor,
};
use std::sync::Arc;
const UNMAPPED: i32 = SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX;

#[derive(Default)]
pub struct ReorderSam {
    pub allow_incomplete_dict_concordance: bool,
    pub allow_contig_length_discordance: bool,
    pub log_dictionaries: bool,
}
#[allow(non_snake_case)]
impl ReorderSam {
    pub fn doWork(
        &self,
        input: &str,
        source: &str,
        output: &str,
        io: &AlignmentIo,
    ) -> NativeResult<()> {
        check_files(&[input, source], Some(output))?;
        io.check_conversion(input, output)?;
        let mut reader = io.reader(input)?;
        let target = SAMSequenceDictionaryExtractor::extractDictionary(source)?
            .ok_or("No reference sequence dictionary found. Aborting.")?;
        let original = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let previous = original.getSequenceDictionary();
        self.printDictionary("SAM/BAM/CRAM file", previous);
        self.printDictionary("Reference", &target);
        let order = self.buildSequenceDictionaryMap(&target, previous)?;
        let mut updated = original.tryClone()?;
        updated.setSequenceDictionary(target);
        let header = Arc::new(updated);
        // If every input contig maps, the private re-sort only rewrites fixed
        // fields. A missing contig can clear MC or edit the CIGAR, so keep the
        // ordinary decoder for that entire traversal.
        let retain = !order.contains(&UNMAPPED)
            && header.getSortOrder() == ruhtsjdk::htsjdk::samtools::SortOrder::coordinate
            && matches!(io.policy.as_str(), "STRICT" | "LENIENT")
            && input.ends_with(".bam")
            && output.ends_with(".bam")
            && std::fs::metadata(input).is_ok_and(|m| m.is_file())
            && std::fs::symlink_metadata(output)
                .is_err_and(|e| e.kind() == std::io::ErrorKind::NotFound);
        let mut writer = io.writer(header.clone(), false, output)?;
        // Match the Java try-with-resources scope even if reading fails. The
        // first failure takes precedence over a later close failure.
        let result = (|| -> NativeResult<()> {
            if reader.hasIndex() {
                for entry in previous.getSequences() {
                    let name = entry.getSequenceName().unwrap_or("null");
                    Self::writeReads(
                        &mut *writer,
                        reader.querySequence(name, 0, 0, false)?,
                        &order,
                        &header,
                    )?;
                }
                Self::writeReads(&mut *writer, reader.queryUnmapped()?, &order, &header)
            } else {
                let records = if retain {
                    reader.coordinate_sort_iterator()?
                } else {
                    reader.iterator()?
                };
                Self::writeReads(&mut *writer, records, &order, &header)
            }
        })();
        let close = writer.close();
        let _ = reader.close();
        result?;
        close?;
        Ok(())
    }
    fn newOrderIndex(read: &SAMRecord, old: i32, order: &[i32]) -> NativeResult<i32> {
        if old == UNMAPPED {
            return Ok(UNMAPPED);
        }
        if let Some(&mapped) = order.get(old as usize) {
            return Ok(mapped);
        }
        Err(format!("BUG: no mapping found for read {}", read.getSAMString()?).into())
    }
    fn writeReads(
        writer: &mut dyn SAMFileWriter,
        mut iter: SamReadIterator<'_>,
        order: &[i32],
        header: &Arc<SAMFileHeader>,
    ) -> NativeResult<()> {
        for item in iter.by_ref() {
            let mut read = item?;
            let old = read.getReferenceIndex()?;
            let mate = read.getMateReferenceIndex()?;
            let new = Self::newOrderIndex(&read, old, order)?;
            read.setHeader(header.clone())?;
            read.setReferenceIndex(new)?;
            if old != UNMAPPED && new == UNMAPPED {
                read.setAlignmentStart(SAMRecord::NO_ALIGNMENT_START);
                read.setReadUnmappedFlag(true);
                read.setCigarString(SAMRecord::NO_ALIGNMENT_CIGAR);
                read.setMappingQuality(SAMRecord::NO_MAPPING_QUALITY);
            }
            let new_mate = Self::newOrderIndex(&read, mate, order)?;
            if mate != UNMAPPED && new_mate == UNMAPPED {
                read.setMateAlignmentStart(SAMRecord::NO_ALIGNMENT_START);
                read.setMateUnmappedFlag(true);
                read.setAttribute(SAMTag::MC, None)?;
            }
            read.setMateReferenceIndex(new_mate)?;
            writer.addAlignment(read)?;
        }
        iter.close();
        Ok(())
    }
    fn buildSequenceDictionaryMap(
        &self,
        reference: &SAMSequenceDictionary,
        reads: &SAMSequenceDictionary,
    ) -> NativeResult<Vec<i32>> {
        // Every source sequence owns one dense index. Resolve aliases with
        // the input dictionary in the order the reference declares them.
        let mut order = vec![UNMAPPED; reads.getSequences().len()];
        for target in reference.getSequences() {
            let Some(source) = reads.getSequence(target.getSequenceName()) else {
                continue;
            };
            if target.getSequenceLength() != source.getSequenceLength() {
                let msg = format!(
                    "Discordant contig lengths: read {} LN={}, ref {} LN={}",
                    source.getSequenceName().unwrap_or("null"),
                    source.getSequenceLength(),
                    target.getSequenceName().unwrap_or("null"),
                    target.getSequenceLength()
                );
                if !self.allow_contig_length_discordance {
                    return Err(msg.into());
                }
                if self.log_dictionaries {
                    eprintln!("{msg}");
                }
            }
            let slot = order
                .get_mut(source.getSequenceIndex() as usize)
                .ok_or("Invalid sequence index")?;
            *slot = target.getSequenceIndex();
        }
        if !self.allow_incomplete_dict_concordance {
            for source in reads.getSequences() {
                if order.get(source.getSequenceIndex() as usize) == Some(&UNMAPPED) {
                    return Err(format!(
                        "New reference sequence does not contain a matching contig for {}",
                        source.getSequenceName().unwrap_or("null")
                    )
                    .into());
                }
            }
        }
        Ok(order)
    }
    fn printDictionary(&self, name: &str, dict: &SAMSequenceDictionary) {
        if self.log_dictionaries {
            eprintln!("{name}");
            for seq in dict.getSequences() {
                eprintln!(
                    "   SN={} LN={}",
                    seq.getSequenceName().unwrap_or("null"),
                    seq.getSequenceLength()
                );
            }
        }
    }
}
