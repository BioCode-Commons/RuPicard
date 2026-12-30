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

// Only these tool-local validation failures are normal nonzero Picard
// returns. Reader, parser and writer errors remain uncaught exceptions.
#[derive(Debug)]
struct DictionaryRejection(String);

impl std::fmt::Display for DictionaryRejection {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        std::fmt::Display::fmt(&self.0, f)
    }
}

impl std::error::Error for DictionaryRejection {}

#[derive(Default)]
pub struct ReorderSam {
    pub allow_incomplete_dict_concordance: bool,
    pub allow_contig_length_discordance: bool,
    pub log_dictionaries: bool,
}
#[allow(non_snake_case)]
impl ReorderSam {
    /// Preserve Picard's integer return for CLI callers without changing the
    /// existing library API or converting unrelated errors to status codes.
    pub fn doWorkWithStatus(
        &self,
        input: &str,
        source: &str,
        output: &str,
        io: &AlignmentIo,
    ) -> NativeResult<i32> {
        match self.doWork(input, source, output, io) {
            Ok(()) => Ok(0),
            Err(error) if error.is::<DictionaryRejection>() => {
                eprintln!("{error}");
                Ok(1)
            }
            Err(error) => Err(error),
        }
    }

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
        let target =
            SAMSequenceDictionaryExtractor::extractDictionary(source)?.ok_or_else(|| {
                DictionaryRejection("No reference sequence dictionary found. Aborting.".into())
            })?;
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
                    return Err(DictionaryRejection(msg).into());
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
                    return Err(DictionaryRejection(format!(
                        "New reference sequence does not contain a matching contig for {}",
                        source.getSequenceName().unwrap_or("null")
                    ))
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

#[cfg(test)]
#[test]
fn dictionary_status_preserves_library_api_and_unrelated_errors() {
    use std::{
        fs,
        sync::atomic::{AtomicUsize, Ordering},
    };
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    let root = std::env::temp_dir().join(format!(
        "reorder-status-{}-{}",
        std::process::id(),
        NEXT.fetch_add(1, Ordering::Relaxed)
    ));
    fs::create_dir(&root).unwrap();
    let input = root.join("input.sam");
    fs::write(
        &input,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:500\nread1\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\n",
    )
    .unwrap();
    let io = AlignmentIo::default();
    let job = ReorderSam::default();
    for (label, dictionary, expected_message) in [
        (
            "missing",
            "@HD\tVN:1.6\n@SQ\tSN:other\tLN:500\n",
            "New reference sequence does not contain a matching contig for chr1",
        ),
        (
            "length",
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:501\n",
            "Discordant contig lengths: read chr1 LN=500, ref chr1 LN=501",
        ),
    ] {
        let target = root.join(format!("{label}.dict"));
        let output = root.join(format!("{label}.bam"));
        fs::write(&target, dictionary).unwrap();
        // Existing standalone/library callers retain their return type
        // and the original diagnostic, rather than receiving Ok(()).
        let library_result: NativeResult<()> = job.doWork(
            input.to_str().unwrap(),
            target.to_str().unwrap(),
            output.to_str().unwrap(),
            &io,
        );
        assert_eq!(library_result.unwrap_err().to_string(), expected_message);
        assert_eq!(
            job.doWorkWithStatus(
                input.to_str().unwrap(),
                target.to_str().unwrap(),
                output.to_str().unwrap(),
                &io,
            )
            .unwrap(),
            1
        );
        assert!(!output.exists());
    }
    let target = root.join("valid.dict");
    fs::write(&target, "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:500\n").unwrap();
    let output = root.join("valid.bam");
    assert_eq!(
        job.doWorkWithStatus(
            input.to_str().unwrap(),
            target.to_str().unwrap(),
            output.to_str().unwrap(),
            &io,
        )
        .unwrap(),
        0
    );
    let mut reader = io.reader(output.to_str().unwrap()).unwrap();
    assert_eq!(reader.iterator().unwrap().map(Result::unwrap).count(), 1);
    let _ = reader.close();
    assert!(
        job.doWorkWithStatus(
            root.join("absent.sam").to_str().unwrap(),
            target.to_str().unwrap(),
            root.join("absent.bam").to_str().unwrap(),
            &io,
        )
        .is_err()
    );
    let allowed = ReorderSam {
        allow_contig_length_discordance: true,
        ..ReorderSam::default()
    };
    assert_eq!(
        allowed
            .doWorkWithStatus(
                input.to_str().unwrap(),
                root.join("length.dict").to_str().unwrap(),
                root.join("allowed.bam").to_str().unwrap(),
                &io,
            )
            .unwrap(),
        0
    );
    fs::remove_dir_all(root).unwrap();
}
