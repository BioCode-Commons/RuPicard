//! Rewrite reference indices against a target sequence dictionary.
use crate::helpers::{exceptions, hts_records::AlignmentIo, lifecycle::log, uncaught::describe};
use crate::picard::cmdline::command_line_program::{
    NativeResult, check_files, check_files_read_before, local_path,
};
use ruhtsjdk::htsjdk::{
    samtools::{
        BamFileIoUtils, SAMFileHeader, SAMFileWriter, SAMRecord, SAMSequenceDictionary, SAMTag,
        SamReadIterator, SamReader, SamReaderType,
    },
    variant::utils::SAMSequenceDictionaryExtractor,
};
use std::sync::Arc;
const CAUSES: &str = "The index is damaged or belongs to another file, or the file has an empty compressed block between its records.";
const UNMAPPED: i32 = SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX;

#[derive(Default)]
pub struct ReorderSam {
    pub allow_incomplete_dict_concordance: bool,
    pub allow_contig_length_discordance: bool,
}
#[allow(non_snake_case)]
impl ReorderSam {
    pub fn doWork(
        &self,
        input: &str,
        source: &str,
        output: &str,
        io: &AlignmentIo,
    ) -> NativeResult<i32> {
        check_files(&[input], None)?;
        check_files_read_before(&[source], output)?;
        io.check(input, output)?;
        let mut reader = io.reader(input)?;
        let log = log("ReorderSam");
        let Some(target) = SAMSequenceDictionaryExtractor::extractDictionary(source)? else {
            log.error(["No reference sequence dictionary found. Aborting.  You can create a sequence dictionary for the reference fasta using the CreateSequenceDictionary command."]);
            return Ok(1);
        };
        let original = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let previous = original.getSequenceDictionary();
        Self::printDictionary("SAM/BAM/CRAM file", previous);
        Self::printDictionary("Reference", &target);
        let order = match self.buildSequenceDictionaryMap(&target, previous) {
            Err(e) if exceptions::is_instance(e.as_ref(), "picard.PicardException") => {
                log.errorWithThrowable(&describe(e.as_ref()), [""; 0]);
                return Ok(1);
            }
            order => order?,
        };
        let mut updated = original.tryClone()?;
        updated.setSequenceDictionary(target);
        let header = Arc::new(updated);
        log.info(["Writing reads..."]);
        let mut writer = io.writer(header.clone(), false, output)?;
        // Match the Java try-with-resources scope even if reading fails. The
        // first failure takes precedence over a later close failure.
        let result = (|| -> NativeResult<()> {
            if reader.hasIndex() {
                let csi = reader.r#type()? == SamReaderType::BAM_CSI_TYPE;
                let mut total = 0;
                let mut bins = false;
                for (i, entry) in previous.getSequences().iter().enumerate() {
                    let name = entry.getSequenceName().unwrap_or("null");
                    log.infoLazy(|| format!("writing the reads from {name}"));
                    let stated = Self::stated_records(&mut reader, i as i32);
                    bins |= stated > 0;
                    if csi && stated == 0 && Self::has_bins(&mut reader, i as i32)? {
                        return Err(Self::wrong_index(format!(
                            "The index of {input} has bins for {name}, but doesn't state how many records there are."
                        )));
                    }
                    let written = Self::writeReads(
                        &mut *writer,
                        reader.querySequence(name, 0, 0, false)?,
                        &order,
                        &header,
                        name,
                    )?;
                    total += written;
                    if written < stated {
                        let found = format!(
                            "The index of {input} led to {written} records on {name}, but it states {stated}."
                        );
                        if csi {
                            return Err(Self::wrong_index(found));
                        }
                        log.warn([format!(
                            "{found} {CAUSES} Records may be missing in {output}."
                        )]);
                    }
                }
                total += Self::writeReads(
                    &mut *writer,
                    reader.queryUnmapped()?,
                    &order,
                    &header,
                    "unmapped",
                )?;
                if csi {
                    // An index of another file can agree with itself and say nothing about records of
                    // this one. Only a second reading of the file shows it.
                    let all = BamFileIoUtils::count_records(local_path(input)?)?;
                    if total < all {
                        let found = format!(
                            "The index of {input} led to {total} records, but the file has {all}."
                        );
                        if bins {
                            return Err(Self::wrong_index(found));
                        }
                        // Picard ends with 0 if the index has no bins at all.
                        log.warn([format!(
                            "{found} The index belongs to another file, and records are missing in {output}."
                        )]);
                    }
                }
            } else {
                Self::writeReads(
                    &mut *writer,
                    reader.iterator()?,
                    &order,
                    &header,
                    "All reads",
                )?;
            }
            Ok(())
        })();
        let close = writer.close();
        let _ = reader.close();
        result?;
        close?;
        Ok(0)
    }
    /// The number of records that the index states for a sequence, or 0 if it says nothing, as that
    /// of a CRAM file. Picard doesn't look at it, and loses records without a word if the index is
    /// damaged.
    fn stated_records(reader: &mut dyn SamReader, sequence: i32) -> i64 {
        let data = reader
            .getIndex()
            .ok()
            .map(|index| index.getMetaData(sequence));
        let Some(Ok(Some(data))) = data else {
            return 0;
        };
        i64::from(data.getAlignedRecordCount()) + i64::from(data.getUnalignedRecordCount())
    }
    /// With a CSI index Picard often fails or loses records, because HTSJDK reads two offsets from
    /// wrong bins. Here it works, so the command must not lose records and end with 0 instead.
    fn wrong_index(found: String) -> Box<dyn std::error::Error + Send + Sync> {
        exceptions::error(
            "picard.PicardException",
            format!(
                "{found} {CAUSES} The output is incomplete. Make the index anew. If that does not help, write the file anew, for example with samtools view -b."
            ),
        )
        .into()
    }
    fn has_bins(reader: &mut dyn SamReader, sequence: i32) -> NativeResult<bool> {
        let span = reader.getIndex()?.getSpanOverlapping(sequence, 0, 0)?;
        Ok(span.is_some_and(|span| !span.isEmpty()))
    }
    fn newOrderIndex(read: &SAMRecord, old: i32, order: &[i32]) -> NativeResult<i32> {
        if old == UNMAPPED {
            return Ok(UNMAPPED);
        }
        if let Some(&mapped) = order.get(old as usize) {
            return Ok(mapped);
        }
        Err(exceptions::error(
            "picard.PicardException",
            format!("BUG: no mapping found for read {}", read.getSAMString()?),
        )
        .into())
    }
    fn writeReads(
        writer: &mut dyn SAMFileWriter,
        mut iter: SamReadIterator<'_>,
        order: &[i32],
        header: &Arc<SAMFileHeader>,
        name: &str,
    ) -> NativeResult<i64> {
        let log = log("ReorderSam");
        let mut counter = 0i64;
        log.infoLazy(|| format!("  Processing {name}"));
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
            counter = counter.wrapping_add(1);
        }
        iter.close();
        log.infoLazy(|| format!("Wrote {counter} reads"));
        Ok(counter)
    }
    fn buildSequenceDictionaryMap(
        &self,
        reference: &SAMSequenceDictionary,
        reads: &SAMSequenceDictionary,
    ) -> NativeResult<Vec<i32>> {
        // Every source sequence owns one dense index. Resolve aliases with
        // the input dictionary in the order the reference declares them.
        let mut order = vec![UNMAPPED; reads.getSequences().len()];
        let log = log("ReorderSam");
        log.info(["Reordering SAM/BAM/CRAM file:"]);
        for target in reference.getSequences() {
            let Some(source) = reads.getSequence(target.getSequenceName()) else {
                continue;
            };
            if target.getSequenceLength() != source.getSequenceLength() {
                let msg = || {
                    format!(
                        "Discordant contig lengths: read {} LN={}, ref {} LN={}",
                        source.getSequenceName().unwrap_or("null"),
                        source.getSequenceLength(),
                        target.getSequenceName().unwrap_or("null"),
                        target.getSequenceLength()
                    )
                };
                if !self.allow_contig_length_discordance {
                    return Err(exceptions::error("picard.PicardException", msg()).into());
                }
                log.warnLazy(msg);
            }
            log.infoLazy(|| {
                format!(
                    "  Reordering read contig {} [index={}] to => ref contig {} [index={}]\n",
                    source.getSequenceName().unwrap_or("null"),
                    source.getSequenceIndex(),
                    target.getSequenceName().unwrap_or("null"),
                    target.getSequenceIndex()
                )
            });
            let slot = order
                .get_mut(source.getSequenceIndex() as usize)
                .ok_or("Invalid sequence index")?;
            *slot = target.getSequenceIndex();
        }
        if !self.allow_incomplete_dict_concordance {
            for source in reads.getSequences() {
                if order.get(source.getSequenceIndex() as usize) == Some(&UNMAPPED) {
                    return Err(exceptions::error(
                        "picard.PicardException",
                        format!(
                            "New reference sequence does not contain a matching contig for {}",
                            source.getSequenceName().unwrap_or("null")
                        ),
                    )
                    .into());
                }
            }
        }
        Ok(order)
    }
    fn printDictionary(name: &str, dict: &SAMSequenceDictionary) {
        let log = log("ReorderSam");
        log.info([name]);
        for contig in dict.getSequences() {
            log.infoLazy(|| {
                format!(
                    "   SN={} LN={}\n",
                    contig.getSequenceName().unwrap_or("null"),
                    contig.getSequenceLength()
                )
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_input_is_looked_at_first() {
        let job = ReorderSam {
            allow_incomplete_dict_concordance: false,
            allow_contig_length_discordance: false,
        };
        let io = AlignmentIo::default();
        let done = job.doWork("/none/x.bam", "/none/x.dict", "/none/o.bam", &io);
        let expected = "Cannot read non-existent file: file:///none/x.bam";
        assert_eq!(done.unwrap_err().to_string(), expected);
    }
}
