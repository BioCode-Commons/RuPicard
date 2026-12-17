//! Port of `picard/arrays/illumina/Build37ExtendedIlluminaManifestRecordCreator.java` (owner: T32A).

use super::{
    build37_extended_illumina_manifest_record::Extended,
    illumina_manifest::{error, npe},
    illumina_manifest_record::Assay,
};
use crate::helpers::{hts_records::exception, hts_vcf::unmapped};
use ruhtsjdk::htsjdk::samtools::{reference::ReferenceSequenceFile, util::SequenceUtil};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
};
use rupicard_spi::runtime::{self, Level};
use std::collections::BTreeSet;

const CLASS: &str = "picard.arrays.illumina.Build37ExtendedIlluminaManifestRecordCreator";
#[derive(Default)]
pub(super) struct Creator {
    pub inferred: bool,
    pub unsupported: BTreeSet<String>,
}
fn warn<T: Transport>(ch: &mut Channel<T>, text: &str) -> Result<(), Fault> {
    runtime::log(ch, CLASS, Level::Warning, None, &[Value::str(text)])
}
fn sequence<T: Transport>(
    ch: &mut Channel<T>,
    reference: &mut dyn ReferenceSequenceFile,
    chr: &str,
    start: i32,
    end: i32,
) -> Result<String, Fault> {
    let length=reference.getSequenceDictionary().and_then(|d|d.getSequence(chr)).ok_or_else(||npe(ch,"Cannot invoke \"htsjdk.samtools.SAMSequenceRecord.getSequenceLength()\" because the return value of \"htsjdk.samtools.SAMSequenceDictionary.getSequence(String)\" is null"))?.getSequenceLength();
    let seq = reference
        .getSubsequenceAt(chr, start.into(), end.min(length).into())
        .map_err(|e| exception(ch, "htsjdk.samtools.SAMException", Some(e.to_string())))?
        .ok_or_else(|| unmapped("missing subsequence"))?;
    Ok(String::from_utf8_lossy(seq.getBases()).to_ascii_uppercase())
}
fn acgt<T: Transport>(
    ch: &mut Channel<T>,
    what: &str,
    assay: &Assay,
    bases: &str,
) -> Result<(), Fault> {
    if bases.is_empty() || !bases.bytes().all(|b| b"ACGTacgt".contains(&b)) {
        return Err(error(
            ch,
            format!("{what} for record: {assay} contains non-ACGT character(s)"),
        ));
    }
    Ok(())
}

impl Creator {
    pub fn create<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        assay: Assay,
        reference: &mut dyn ReferenceSequenceFile,
    ) -> Result<Extended, Fault> {
        let mut r = Extended {
            assay,
            chrom: String::new(),
            pos: None,
            reference: String::new(),
            a: String::new(),
            b: String::new(),
            rs: None,
            flag: "PASS".into(),
        };
        let a = &r.assay;
        if a.chrom == "0" || a.pos == 0 {
            r.flag = "ILLUMINA_FLAGGED".into();
            return Ok(r);
        }
        if a.major() != "37" {
            self.unsupported.insert(a.major().into());
            r.flag = "UNSUPPORTED_GENOME_BUILD".into();
            return Ok(r);
        }
        r.chrom = a.chrom.clone();
        r.pos = Some(a.pos);
        let pos = a.pos;
        let mut seq =
            |ch: &mut Channel<T>, start, end| sequence(ch, reference, &a.chrom, start, end);
        let positive = match a.reference.chars().next() {
            Some('+') => true,
            Some('-') => false,
            _ => {
                self.inferred = true;
                if a.indel() {
                    match a.strand.as_str() {
                        "PLUS" => true,
                        "MINUS" => false,
                        v => {
                            return Err(error(
                                ch,
                                format!("Unexpected value for Illumina Strand: {v}"),
                            ));
                        }
                    }
                } else {
                    let probe = if a.ambiguous() {
                        a.probe.get(..a.probe.len().saturating_sub(1)).unwrap_or("")
                    } else {
                        &a.probe
                    };
                    acgt(ch, "AlleleAProbeSeq", a, probe)?;
                    let n = probe.len() as i32;
                    let forward = seq(ch, pos.wrapping_sub(n), pos.wrapping_sub(1))?;
                    let reverse = SequenceUtil::reverseComplement(&seq(
                        ch,
                        pos.wrapping_add(1),
                        pos.wrapping_add(n),
                    )?);
                    if forward != probe && reverse != probe {
                        r.flag = "PROBE_SEQUENCE_MISMATCH".into();
                        warn(ch, &format!("Error in getStrand.  Record:{a}"))?;
                        warn(ch, "  Couldn't find alleleAProbeSeq in reference")?;
                        for text in [
                            format!("  AlleleAProbeSeq: {}", a.probe),
                            format!("  Reference:       {forward}"),
                            format!("  Reverse Ref:     {reverse}"),
                        ] {
                            runtime::log(ch, CLASS, Level::Debug, None, &[Value::str(&text)])?;
                        }
                        return Ok(r);
                    }
                    forward == probe
                }
            }
        };
        if a.indel() {
            process_indel(ch, &mut r, reference, positive)?;
            return Ok(r);
        }
        for (i, out) in [(1, &mut r.a), (3, &mut r.b)] {
            let s = a.snp.get(i..i + 1).ok_or_else(|| {
                exception(
                    ch,
                    "java.lang.StringIndexOutOfBoundsException",
                    Some(format!("begin {i}, end {}, length {}", i + 1, a.snp.len())),
                )
            })?;
            *out = if positive {
                s.into()
            } else {
                SequenceUtil::reverseComplement(s)
            };
        }
        if a.ambiguous() {
            if a.probe_b.is_empty() {
                r.flag = "MISSING_ALLELE_B_PROBESEQ".into();
                warn(ch, &format!("Error in processSnp.  Record:{a}"))?;
                warn(ch, "  Ambiguous probe without alleleBProbeSeq")?;
            } else {
                let pa = a.probe.chars().last().unwrap_or_default().to_string();
                let pb = a.probe_b.chars().last().unwrap_or_default().to_string();
                acgt(ch, "AlleleAProbeSeq", a, &pa)?;
                acgt(ch, "AlleleBProbeSeq", a, &pb)?;
                if positive && pa != r.a && pb != r.b {
                    r.a = pa;
                    r.b = pb;
                }
            }
        }
        r.reference = seq(ch, pos, pos)?;
        Ok(r)
    }
}

// Picard scores a deletion and an insertion separately, after shifting
// repeats from the left context into the right context.
fn left_shift<T: Transport>(
    ch: &mut Channel<T>,
    mut left: String,
    indel: &str,
    mut right: String,
) -> Result<(String, String), Fault> {
    while left.ends_with(indel) {
        left.truncate(left.len() - indel.len());
        right.insert_str(0, indel);
    }
    loop {
        let last = left.chars().last().ok_or_else(|| {
            exception(
                ch,
                "java.lang.StringIndexOutOfBoundsException",
                Some("String index out of range: -1".into()),
            )
        })?;
        if !indel.chars().all(|c| c == last) {
            break;
        }
        right.insert(0, last);
        left.pop();
    }
    Ok((left, right))
}

fn source_parts(source: &str) -> Option<(String, &str, String, String)> {
    let iupac = |c: char| "ACGTRYSWKMBDHVNacgtryswkmbdhvn".contains(c);
    for (i, _) in source.match_indices('[') {
        let Some((middle, right)) = source[i + 1..].split_once(']') else {
            continue;
        };
        let Some((before, variant)) = middle.split_once('/') else {
            continue;
        };
        if before.len() != 1
            || !"ACGTacgt-".contains(before)
            || !variant.bytes().all(|b| b"ACGTacgt".contains(&b))
        {
            continue;
        }
        let left = source[..i].rsplit(|c| !iupac(c)).next().unwrap_or_default();
        let right = right.split(|c| !iupac(c)).next().unwrap_or_default();
        return Some((
            left.to_ascii_uppercase(),
            before,
            variant.to_ascii_uppercase(),
            right.to_ascii_uppercase(),
        ));
    }
    None
}
fn process_indel<T: Transport>(
    ch: &mut Channel<T>,
    r: &mut Extended,
    reference: &mut dyn ReferenceSequenceFile,
    positive: bool,
) -> Result<(), Fault> {
    let a = &r.assay;
    let Some((mut left, before, mut variant, mut right)) = source_parts(&a.source) else {
        return Err(error(
            ch,
            format!(
                "Could not find the pattern V[W/X]Y in the SourceSeq: {}",
                a.source
            ),
        ));
    };
    if before != "-" {
        return Err(error(ch, format!("Unexpected allele '-' Record: {a}")));
    }
    acgt(ch, "Indel sequence", a, &variant)?;
    if (a.source_strand == a.strand) != positive {
        (left, right) = (
            SequenceUtil::reverseComplement(&right),
            SequenceUtil::reverseComplement(&left),
        );
        variant = SequenceUtil::reverseComplement(&variant);
    }
    let (left, right) = left_shift(ch, left, &variant, right)?;
    let mut seq = |ch: &mut Channel<T>, start, end| sequence(ch, reference, &a.chrom, start, end);
    let p = a.pos;
    let n = variant.len() as i32;
    let matches = seq(ch, p, p.wrapping_add(n).wrapping_sub(1))? == variant;
    let mut score = |ch: &mut Channel<T>, offset: i32, extra: i32| -> Result<(f64, usize), Fault> {
        let start = p.wrapping_add(offset);
        let end = start.wrapping_add(extra);
        let l = seq(
            ch,
            start.wrapping_sub(left.len() as i32),
            start.wrapping_sub(1),
        )?;
        let h = seq(
            ch,
            end,
            end.wrapping_add(right.len() as i32).wrapping_sub(1),
        )?;
        let total = l.len().min(left.len()) + h.len().min(right.len()) + extra as usize;
        let (l, h) = left_shift(ch, l, &variant, h)?;
        let suffix = l
            .bytes()
            .rev()
            .zip(left.bytes().rev())
            .take_while(|(x, y)| x == y)
            .count();
        let prefix = h
            .bytes()
            .zip(right.bytes())
            .take_while(|(x, y)| x == y)
            .count();
        Ok((
            (prefix + suffix + extra as usize) as f64 / total as f64,
            prefix.min(suffix),
        ))
    };
    let mut deletion = score(ch, 0, n)?;
    if !matches {
        deletion.0 = 0.0;
    }
    let insertion = score(ch, 1, 0)?;
    let del = matches && deletion.0 > insertion.0 && deletion.1 >= 1;
    let ins = insertion.0 > deletion.0 && insertion.1 >= 1;
    if !del && !ins {
        r.flag = "INDEL_NOT_FOUND".into();
        warn(ch, &format!("Error in processIndel.  Record: {a}"))?;
        warn(
            ch,
            "  Couldn't find source sequence with or without variant in reference",
        )?;
        return Ok(());
    }
    let pos = p.wrapping_sub(i32::from(del));
    r.pos = Some(pos);
    let base = seq(ch, pos, pos)?;
    let extended = format!("{base}{variant}");
    r.reference = if del { extended.clone() } else { base.clone() };
    (r.a, r.b) = if a.snp == "[I/D]" {
        (extended, base)
    } else {
        (base, extended)
    };
    Ok(())
}
