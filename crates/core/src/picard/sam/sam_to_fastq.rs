//! Port of `picard/sam/SamToFastq.java` (owner: T04).
//! FASTQ-WRITERS leaves one distinct writer and optional interleaving.

use ruhtsjdk::htsjdk::samtools::fastq::FastqRecord;
use ruhtsjdk::htsjdk::samtools::util::{SequenceUtil, TrimmingUtil};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMTagValue, SAMUtils, SamReader};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime;
use std::collections::HashMap;

use super::sam_to_fastq_with_tags::TagGroup;
use crate::helpers::{hts_fastq as fq, hts_records as hts};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::{picard_exception, throwable};

const CLASS: &str = "picard.sam.SamToFastq";

#[derive(Clone, Copy, Debug, Default)]
pub struct SamToFastq;

struct Options {
    interleave: bool,
    reverse: bool,
    non_pf: bool,
    non_primary: bool,
    clipping: Option<(String, String)>,
    minimum: i32,
    trim: [i32; 2],
    max: [Option<i32>; 2],
    quality: Option<i32>,
}

impl Options {
    fn read<T: Transport>(clp: &mut Clp<'_, T>) -> Result<Self, Fault> {
        Ok(Self {
            interleave: fq::flag(clp, CLASS, "INTERLEAVE")?,
            reverse: fq::flag(clp, CLASS, "RE_REVERSE")?,
            non_pf: fq::flag(clp, CLASS, "INCLUDE_NON_PF_READS")?,
            non_primary: fq::flag(clp, CLASS, "INCLUDE_NON_PRIMARY_ALIGNMENTS")?,
            clipping: fq::text(clp, CLASS, "CLIPPING_ATTRIBUTE")?.zip(fq::text(
                clp,
                CLASS,
                "CLIPPING_ACTION",
            )?),
            minimum: fq::number(clp, CLASS, "CLIPPING_MIN_LENGTH")?.unwrap_or_default(),
            trim: [
                fq::number(clp, CLASS, "READ1_TRIM")?.unwrap_or_default(),
                fq::number(clp, CLASS, "READ2_TRIM")?.unwrap_or_default(),
            ],
            max: [
                fq::number(clp, CLASS, "READ1_MAX_BASES_TO_WRITE")?,
                fq::number(clp, CLASS, "READ2_MAX_BASES_TO_WRITE")?,
            ],
            quality: fq::number(clp, CLASS, "QUALITY")?,
        })
    }

    fn write<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        writer: &mut fq::Writer,
        read: &SAMRecord,
        mate: Option<usize>,
    ) -> Result<(), Fault> {
        let original = read.getReadName().unwrap_or_default();
        let mut name = String::with_capacity(original.len() + 2);
        name.push_str(original);
        if let Some(index) = mate {
            name.push_str(["/1", "/2"][index]);
        }
        let mut seq = read.getReadString().map_err(|e| fq::record_error(ch, e))?;
        let mut qual = read
            .getBaseQualityString()
            .map_err(|e| fq::record_error(ch, e))?
            .unwrap_or_default();
        let negative = read.getReadNegativeStrandFlag();
        if let Some((tag, action)) = &self.clipping
            && let Some(attr) = read.getAttribute(tag.as_str()).map_err(|e| {
                hts::exception(ch, e.className(), e.getMessageOrNull().map(str::to_owned))
            })?
        {
            let SAMTagValue::Integer(mut point) = *attr else {
                // Observed on the stock clip-text-X case.
                let ty = attr.className();
                return Err(hts::exception(
                    ch,
                    "java.lang.ClassCastException",
                    Some(format!(
                        "class {ty} cannot be cast to class java.lang.Integer ({ty} and java.lang.Integer are in module java.base of loader 'bootstrap')"
                    )),
                ));
            };
            if point < self.minimum {
                point = self.minimum.min(seq.len() as i32);
            }
            match action.as_str() {
                "X" => {
                    seq = clip(ch, &seq, point, None, negative)?;
                    qual = clip(ch, &qual, point, None, negative)?;
                }
                "N" => seq = clip(ch, &seq, point, Some('N'), negative)?,
                _ => {
                    let score = action
                        .parse::<i32>()
                        .map_err(|_| Fault::Internal("unvalidated clipping action".into()))?
                        as u8;
                    let new = SAMUtils::phredToFastqScore(i32::from(score))
                        .map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage())))?;
                    qual = clip(ch, &qual, point, Some(new), negative)?;
                }
            }
        }
        if self.reverse && negative {
            if seq.is_ascii() {
                let mut bases = seq.into_bytes();
                SequenceUtil::reverseComplementInPlace(&mut bases);
                seq = String::from_utf8(bases).expect("complement preserves ASCII");
            } else {
                seq = SequenceUtil::reverseComplement(&seq);
            }
            if qual.is_ascii() {
                let mut scores = qual.into_bytes();
                scores.reverse();
                qual = String::from_utf8(scores).expect("reversing ASCII");
            } else {
                qual = qual.chars().rev().collect();
            }
        }
        let index = mate.unwrap_or_default();
        let trim = self.trim[index];
        if trim > 0 {
            seq = substring(ch, &seq, trim, seq.len() as i32)?.to_owned();
            qual = substring(ch, &qual, trim, qual.len() as i32)?.to_owned();
        }
        if let Some(q) = self.quality {
            let scores = SAMUtils::fastqToPhred(qual.as_str())
                .map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage())))?
                .unwrap_or_default();
            let end = TrimmingUtil::findQualityTrimPoint(&scores, q).max(1);
            if end < scores.len() as i32 {
                seq = substring(ch, &seq, 0, end)?.to_owned();
                qual.truncate(end as usize);
            }
        }
        if let Some(end) = self.max[index]
            && end < seq.len() as i32
        {
            seq = substring(ch, &seq, 0, end)?.to_owned();
            qual = substring(ch, &qual, 0, end)?.to_owned();
        }
        writer.write(&FastqRecord::new(
            Some(&name),
            Some(&seq),
            Some(""),
            Some(&qual),
        ));
        Ok(())
    }
}

// Sequence and FASTQ quality strings are ASCII. Bounds diagnostics were
// observed on clip-0-X, clip-99-X and trim-too-much on the pinned JVM.
fn substring<'a, T: Transport>(
    ch: &mut Channel<T>,
    src: &'a str,
    begin: i32,
    end: i32,
) -> Result<&'a str, Fault> {
    if let Some(part) = src.get(begin as usize..end as usize) {
        return Ok(part);
    }
    let message = runtime::format(
        ch,
        "begin %d, end %d, length %d",
        &[
            Value::Int(begin),
            Value::Int(end),
            Value::Int(src.len() as i32),
        ],
    )?;
    Err(throwable(
        ch,
        "java.lang.StringIndexOutOfBoundsException",
        Some(&message),
        None,
    ))
}

fn clip<T: Transport>(
    ch: &mut Channel<T>,
    src: &str,
    point: i32,
    replace: Option<char>,
    negative: bool,
) -> Result<String, Fault> {
    let len = src.len() as i32;
    let keep = point.wrapping_sub(1);
    let part = if negative {
        substring(ch, src, len.wrapping_sub(keep), len)?
    } else {
        substring(ch, src, 0, keep)?
    };
    let Some(c) = replace else {
        return Ok(part.to_owned());
    };
    let fill = c.to_string().repeat(src.len() - part.len());
    Ok(if negative {
        fill + part
    } else {
        part.to_owned() + &fill
    })
}

pub(super) fn validation<T: Transport>(
    clp: &mut Clp<'_, T>,
) -> Result<Vec<Option<JavaString>>, Fault> {
    let mut errors = Vec::new();
    let attr = fq::text(clp, CLASS, "CLIPPING_ATTRIBUTE")?;
    let action = fq::text(clp, CLASS, "CLIPPING_ACTION")?;
    if attr.is_some() != action.is_some() {
        errors.push(Some(JavaString::of(
            "Both or neither of CLIPPING_ATTRIBUTE and CLIPPING_ACTION should be set.",
        )));
    }
    if let Some(a) = action
        && a != "N"
        && a != "X"
        && a.parse::<i32>().is_err()
    {
        errors.push(Some(JavaString::of(
            "CLIPPING ACTION must be one of: N, X, or an integer",
        )));
    }
    Ok(errors)
}

impl<T: Transport> Program<T> for SamToFastq {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        let errors = validation(clp)?;
        Ok((!errors.is_empty()).then_some(errors))
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        run(clp, None)
    }
}

pub(super) fn run<T: Transport>(
    clp: &mut Clp<'_, T>,
    tags: Option<TagGroup>,
) -> Result<i32, Fault> {
    let opts = Options::read(clp)?;
    let common = hts::common(clp)?;
    let input = hts::file(clp, CLASS, "INPUT")?;
    let output = hts::file(clp, CLASS, "FASTQ")?;
    let ch = &mut *clp.ch;
    let mut reader = hts::pipeline_reader(ch, &input, &common.validation_stringency)?;
    let mut writer = fq::Writer::open(ch, &output, common.create_md5_file)?;
    let mut pending = HashMap::<String, SAMRecord>::new();
    let mut extra = None;
    // Keep the most recent unpaired read outside the map. Adjacent mates
    // need neither an owned key nor a hash lookup. On a gap, preserve the
    // earlier read for the same arbitrary pairing order as before.
    let mut recent: Option<SAMRecord> = None;
    let result = (|| {
        if let Some(group) = &tags {
            extra = Some(group.open(ch, &output, common.create_md5_file)?);
        }
        let mut progress = hts::Progress::new(ch)?;
        for rec in reader.iterator().map_err(|e| hts::read_error(ch, e))? {
            let rec = rec.map_err(|e| hts::read_error(ch, e))?;
            let mut save = false;
            if (!rec.isSecondaryOrSupplementary() || opts.non_primary)
                && (!rec.getReadFailsVendorQualityCheckFlag() || opts.non_pf)
            {
                rec.getReadGroup().map_err(|e| fq::record_error(ch, e))?;
                if rec.getReadPairedFlag() {
                    let name = rec.getReadName().unwrap_or_default();
                    let previous = if recent
                        .as_ref()
                        .is_some_and(|r| r.getReadName().unwrap_or_default() == name)
                    {
                        recent.take()
                    } else {
                        pending.remove(name)
                    };
                    if let Some(previous) = previous {
                        let first = rec
                            .getFirstOfPairFlag()
                            .map_err(|e| fq::record_error(ch, e))?;
                        if !(previous
                            .getFirstOfPairFlag()
                            .map_err(|e| fq::record_error(ch, e))?
                            && rec
                                .getSecondOfPairFlag()
                                .map_err(|e| fq::record_error(ch, e))?
                            || first
                                && previous
                                    .getSecondOfPairFlag()
                                    .map_err(|e| fq::record_error(ch, e))?)
                        {
                            return Err(picard_exception(
                                ch,
                                &JavaString::of(&format!("Illegal mate state: {name}")),
                            ));
                        }
                        let (r1, r2) = if first {
                            (&rec, &previous)
                        } else {
                            (&previous, &rec)
                        };
                        opts.write(ch, &mut writer, r1, Some(0))?;
                        if !opts.interleave {
                            return Err(picard_exception(
                                ch,
                                &JavaString::of(
                                    "Input contains paired reads but no SECOND_END_FASTQ specified.",
                                ),
                            ));
                        }
                        opts.write(ch, &mut writer, r2, Some(1))?;
                        if let (Some(group), Some(out)) = (&tags, &mut extra) {
                            group.write(ch, out, r1, "/1")?;
                            group.write(ch, out, r2, "/2")?;
                        }
                    } else {
                        save = true;
                    }
                } else {
                    opts.write(ch, &mut writer, &rec, None)?;
                    if let (Some(group), Some(out)) = (&tags, &mut extra) {
                        group.write(ch, out, &rec, "")?;
                    }
                }
            }
            progress.record(ch, CLASS, "Processed", &rec)?;
            if save && let Some(older) = recent.replace(rec) {
                pending.insert(older.getReadName().unwrap_or_default().to_owned(), older);
            }
        }
        let _ = reader.close();
        writer.close(ch)?;
        if let Some(out) = &mut extra {
            out.close(ch)?;
        }
        Ok(())
    })();
    if let Err(e) = result {
        // Picard has no finally. Dropping a BufWriter would flush a partial tail.
        std::mem::forget(writer);
        std::mem::forget(extra);
        return Err(e);
    }
    let unmatched = pending.len() + usize::from(recent.is_some());
    if unmatched != 0 && common.validation_stringency != "SILENT" {
        let message = runtime::format(
            ch,
            "SAM validation error: ERROR::MATE_NOT_FOUND:Found %d unpaired mates",
            &[Value::Int(unmatched as i32)],
        )?;
        if common.validation_stringency == "STRICT" {
            return Err(throwable(
                ch,
                "htsjdk.samtools.SAMFormatException",
                Some(&message),
                None,
            ));
        }
        runtime::println(
            ch,
            runtime::Stream::Err,
            &Value::Str(JavaString::of(&format!("Ignoring {message}"))),
        )?;
    }
    Ok(0)
}
