//! Port of `picard/sam/ReorderSam.java` (owner: T02).

use ruhtsjdk::htsjdk::samtools::{
    FactorySAMFileWriter, SAMException, SAMFileHeader, SAMHeaderError, SAMRecord,
    SAMSequenceDictionary, SAMTag, SamReadIterator, SamReader,
};
use ruhtsjdk::htsjdk::variant::utils::DictionaryType;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime::{self, Level};
use std::sync::Arc;

use crate::helpers::{hts_records as hts, hts_records2 as bam};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;

const CLASS: &str = "picard.sam.ReorderSam";
const UNMAPPED: i32 = SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX;

#[derive(Default)]
pub struct ReorderSam;

fn log<T: Transport>(ch: &mut Channel<T>, level: Level, message: &str) -> Result<(), Fault> {
    runtime::log(
        ch,
        CLASS,
        level,
        None,
        &[Value::Str(JavaString::of(message))],
    )?;
    ch.flush()
}

fn print_dictionary<T: Transport>(
    ch: &mut Channel<T>,
    name: &str,
    dict: &SAMSequenceDictionary,
) -> Result<(), Fault> {
    log(ch, Level::Info, name)?;
    for rec in dict.getSequences() {
        let msg = runtime::format(
            ch,
            "   SN=%s LN=%d%n",
            &[
                Value::Str(JavaString::of(rec.getSequenceName().unwrap_or("null"))),
                Value::Int(rec.getSequenceLength()),
            ],
        )?;
        runtime::log(ch, CLASS, Level::Info, None, &[Value::Str(msg)])?;
    }
    ch.flush()
}

// Picard catches the dictionary-map exception, logs its stack and returns 1.
fn reject<T: Transport>(ch: &mut Channel<T>, message: &str) -> Result<Option<Vec<i32>>, Fault> {
    let error = picard_exception(ch, &JavaString::of(message));
    let Fault::Thrown(token) = error else {
        return Err(error);
    };
    runtime::log(ch, CLASS, Level::Error, Some(token.id), &[])?;
    ch.flush()?;
    runtime::token_release(ch, token.id)?;
    Ok(None)
}

fn mapping<T: Transport>(
    ch: &mut Channel<T>,
    reads: &SAMSequenceDictionary,
    reference: &SAMSequenceDictionary,
    incomplete: bool,
    discordant: bool,
) -> Result<Option<Vec<i32>>, Fault> {
    print_dictionary(ch, "SAM/BAM/CRAM file", reads)?;
    print_dictionary(ch, "Reference", reference)?;
    log(ch, Level::Info, "Reordering SAM/BAM/CRAM file:")?;
    // Sequence indices are dense. Iterate the dictionaries in their own
    // order, never the map (which Picard uses only for lookup).
    let mut order = vec![UNMAPPED; reads.getSequences().len()];
    for target in reference.getSequences() {
        let Some(source) = reads.getSequence(target.getSequenceName()) else {
            continue;
        };
        let old = Value::Str(JavaString::of(source.getSequenceName().unwrap_or("null")));
        let new = Value::Str(JavaString::of(target.getSequenceName().unwrap_or("null")));
        if source.getSequenceLength() != target.getSequenceLength() {
            let msg = runtime::format(
                ch,
                "Discordant contig lengths: read %s LN=%d, ref %s LN=%d",
                &[
                    old.clone(),
                    Value::Int(source.getSequenceLength()),
                    new.clone(),
                    Value::Int(target.getSequenceLength()),
                ],
            )?;
            if !discordant {
                return reject(ch, &msg.to_string_lossy());
            }
            runtime::log(ch, CLASS, Level::Warning, None, &[Value::Str(msg)])?;
        }
        let msg = runtime::format(
            ch,
            "  Reordering read contig %s [index=%d] to => ref contig %s [index=%d]%n",
            &[
                old,
                Value::Int(source.getSequenceIndex()),
                new,
                Value::Int(target.getSequenceIndex()),
            ],
        )?;
        runtime::log(ch, CLASS, Level::Info, None, &[Value::Str(msg)])?;
        order[source.getSequenceIndex() as usize] = target.getSequenceIndex();
    }
    ch.flush()?;
    if !incomplete && let Some(i) = order.iter().position(|&x| x == UNMAPPED) {
        let name = reads.getSequences()[i].getSequenceName().unwrap_or("null");
        return reject(
            ch,
            &format!("New reference sequence does not contain a matching contig for {name}"),
        );
    }
    Ok(Some(order))
}

fn new_index<T: Transport>(
    ch: &mut Channel<T>,
    order: &[i32],
    old: i32,
    read: &SAMRecord,
) -> Result<i32, Fault> {
    if old == UNMAPPED {
        return Ok(UNMAPPED);
    }
    if let Some(&i) = order.get(old as usize) {
        return Ok(i);
    }
    let line = read.getSAMString().map_err(|e| bam::record_error(ch, e))?;
    Err(picard_exception(
        ch,
        &JavaString::of(&format!("BUG: no mapping found for read {line}")),
    ))
}

struct Output<'a> {
    path: &'a str,
    header: Arc<SAMFileHeader>,
    writer: FactorySAMFileWriter<'static>,
    order: Vec<i32>,
}

impl Output<'_> {
    fn write_reads<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        mut iter: SamReadIterator<'_>,
        name: &str,
    ) -> Result<(), Fault> {
        log(ch, Level::Info, &format!("  Processing {name}"))?;
        let mut count = 0i64;
        for read in iter.by_ref() {
            count = count.wrapping_add(1);
            let mut read = read.map_err(|e| hts::read_error(ch, e))?;
            let old = read
                .getReferenceIndex()
                .map_err(|e| bam::record_error(ch, e))?;
            let mate = read
                .getMateReferenceIndex()
                .map_err(|e| bam::record_error(ch, e))?;
            let new = new_index(ch, &self.order, old, &read)?;
            read.setHeader(self.header.clone())
                .map_err(|e| bam::record_error(ch, e))?;
            read.setReferenceIndex(new)
                .map_err(|e| bam::record_error(ch, e))?;
            if old != UNMAPPED && new == UNMAPPED {
                read.setAlignmentStart(SAMRecord::NO_ALIGNMENT_START);
                read.setReadUnmappedFlag(true);
                read.setCigarString(SAMRecord::NO_ALIGNMENT_CIGAR);
                read.setMappingQuality(SAMRecord::NO_MAPPING_QUALITY);
            }
            let new_mate = new_index(ch, &self.order, mate, &read)?;
            if mate != UNMAPPED && new_mate == UNMAPPED {
                read.setMateAlignmentStart(SAMRecord::NO_ALIGNMENT_START);
                read.setMateUnmappedFlag(true);
                read.setAttribute(SAMTag::MC, None)
                    .map_err(|e| bam::record_error(ch, e.into()))?;
            }
            read.setMateReferenceIndex(new_mate)
                .map_err(|e| bam::record_error(ch, e))?;
            self.writer
                .addAlignment(read)
                .map_err(|e| hts::write_error(ch, e, self.path))?;
        }
        iter.close();
        let msg = runtime::format(ch, "Wrote %d reads", &[Value::Long(count)])?;
        runtime::log(ch, CLASS, Level::Info, None, &[Value::Str(msg)])?;
        ch.flush()
    }
}

impl<T: Transport> Program<T> for ReorderSam {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        let source = hts::file(clp, CLASS, "SEQUENCE_DICTIONARY")?;
        let incomplete = bam::flag(clp, CLASS, "ALLOW_INCOMPLETE_DICT_CONCORDANCE")?;
        let discordant = bam::flag(clp, CLASS, "ALLOW_CONTIG_LENGTH_DISCORDANCE")?;
        let (input, output) = hts::paths(clp, CLASS)?;
        let ch = &mut *clp.ch;
        let mut reader = hts::open(ch, &input, &opts.validation_stringency)?;
        let kind = if source.ends_with(".dict") {
            DictionaryType::DICTIONARY
        } else {
            DictionaryType::FASTA
        };
        let dict = kind.extractDictionary(&source).map_err(|e| {
            if let Some(sam) = e
                .get_ref()
                .and_then(|inner| inner.downcast_ref::<SAMException>())
            {
                bam::sam_error(ch, sam)
            } else if let Some(h) = e
                .get_ref()
                .and_then(|inner| inner.downcast_ref::<SAMHeaderError>())
            {
                hts::exception(ch, h.className(), Some(h.getMessage()))
            } else {
                hts::exception(ch, "htsjdk.samtools.SAMException", Some(e.to_string()))
            }
        })?;
        let Some(dict) = dict else {
            log(
                ch,
                Level::Error,
                "No reference sequence dictionary found. Aborting.  You can create a sequence dictionary for the reference fasta using the CreateSequenceDictionary command.",
            )?;
            let _ = reader.close();
            return Ok(1);
        };
        let original = reader
            .getSharedFileHeader()
            .ok_or_else(|| Fault::Internal("missing SAM header".into()))?;
        let old = original.getSequenceDictionary();
        let Some(order) = mapping(ch, old, &dict, incomplete, discordant)? else {
            let _ = reader.close();
            return Ok(1);
        };
        let mut header = original
            .tryClone()
            .map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage())))?;
        header.setSequenceDictionary(dict);
        let header = Arc::new(header);
        log(ch, Level::Info, "Writing reads...")?;
        let indexed = reader.hasIndex();
        let writer = bam::writer(ch, header.clone(), &output, &opts, false, true)?;
        let mut out = Output {
            path: &output,
            header,
            writer,
            order,
        };
        let result = (|| {
            if indexed {
                for seq in old.getSequences() {
                    let name = seq.getSequenceName().unwrap_or("null");
                    log(ch, Level::Info, &format!("writing the reads from {name}"))?;
                    let iter = reader
                        .querySequence(name, 0, 0, false)
                        .map_err(|e| hts::read_error(ch, e))?;
                    out.write_reads(ch, iter, name)?;
                }
                let iter = reader.queryUnmapped().map_err(|e| hts::read_error(ch, e))?;
                out.write_reads(ch, iter, "unmapped")
            } else {
                let iter = reader.iterator().map_err(|e| hts::read_error(ch, e))?;
                out.write_reads(ch, iter, "All reads")
            }
        })();
        // try-with-resources drains the sort even after an input error.
        let close = out
            .writer
            .close()
            .map_err(|e| hts::write_error(ch, e, &output));
        let _ = reader.close();
        if let (Err(Fault::Thrown(first)), Err(Fault::Thrown(second))) = (&result, &close) {
            runtime::token_suppress(ch, first.id, second.id)?;
            runtime::token_release(ch, second.id)?;
        }
        result.and(close)?;
        Ok(0)
    }
}
