//! Build37ExtendedIlluminaManifestRecordCreator from Picard 3.5.0.
#![allow(non_snake_case)]

use super::{
    build37_extended_illumina_manifest_record::{
        Build37ExtendedIlluminaManifestRecord as Extended, Flag,
    },
    illumina_manifest_record::{IlluminaManifestRecord as Record, IlluminaStrand},
};
use crate::helpers::{exceptions, lifecycle, strings::decode_utf8};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::{
    samtools::{
        liftover::LiftOver,
        reference::{ReferenceSequenceFile, ReferenceSequenceFileFactory},
        util::{Interval, SequenceUtil},
    },
    tribble::annotation::Strand,
};
use rupicard_commons_lang::string_utils;
use rupicard_jdk::java::lang::throwable::JavaException;
use std::{
    collections::{BTreeMap, BTreeSet},
    path::PathBuf,
};

/// The reference readers are reused across calls. A chain is opened when a
/// supported non-target build is encountered, just as in the original.
pub struct Build37ExtendedIlluminaManifestRecordCreator {
    target_build: String,
    references: BTreeMap<String, Box<dyn ReferenceSequenceFile>>,
    chains: BTreeMap<String, PathBuf>,
    unsupported: BTreeSet<String>,
    strand_defined: bool,
}

fn log() -> ruhtsjdk::htsjdk::samtools::util::Log {
    lifecycle::log("Build37ExtendedIlluminaManifestRecordCreator")
}

fn null_sequence() -> JavaException {
    exceptions::error(
        "java.lang.NullPointerException",
        r#"Cannot invoke "java.lang.CharSequence.length()" because "this.text" is null"#,
    )
}

fn length(s: &str) -> i32 {
    if s.is_ascii() {
        s.len() as i32
    } else {
        s.encode_utf16().count() as i32
    }
}

fn substring(s: &str, begin: i32, end: i32) -> NativeResult<String> {
    let size = length(s);
    if begin < 0 || end > size || begin > end {
        return Err(exceptions::error(
            "java.lang.StringIndexOutOfBoundsException",
            format!("begin {begin}, end {end}, length {size}"),
        )
        .into());
    }
    if s.is_ascii() {
        return Ok(s[begin as usize..end as usize].to_owned());
    }
    let units: Vec<_> = s
        .encode_utf16()
        .skip(begin as usize)
        .take((end - begin) as usize)
        .collect();
    Ok(String::from_utf16_lossy(&units))
}

fn site(r: &Extended) -> NativeResult<(&str, i32)> {
    let chr = r
        .getB37Chr()
        .ok_or_else(|| exceptions::error("java.lang.NullPointerException", "missing b37Chr"))?;
    let pos = r
        .getB37Pos()
        .ok_or_else(|| exceptions::error("java.lang.NullPointerException", "missing b37Pos"))?;
    Ok((chr, pos))
}

impl Build37ExtendedIlluminaManifestRecordCreator {
    pub const BUILD_37: &'static str = "37";
    pub const IUPAC_NUCLEOTIDE_CODES: &'static str = "ACGTRYSWKMBDHVNacgtryswkmbdhvn";
    pub const ACGT_CODES: &'static str = "ACGTacgt";
    pub const FIVE_PRIME_SEQUENCE: usize = 1;
    pub const PRE_INDEL_SEQUENCE: usize = 2;
    pub const INDEL_SEQUENCE: usize = 3;
    pub const THREE_PRIME_SEQUENCE: usize = 4;

    pub fn new(
        target: &str,
        references: BTreeMap<String, PathBuf>,
        chains: BTreeMap<String, PathBuf>,
    ) -> NativeResult<Self> {
        let mut readers = BTreeMap::new();
        for (key, path) in references {
            let file = ReferenceSequenceFileFactory::getReferenceSequenceFile(path)
                .map_err(|e| e.toString())?;
            readers.insert(key, file);
        }
        Ok(Self::from_readers(target, readers, chains))
    }

    pub fn from_readers(
        target: &str,
        references: BTreeMap<String, Box<dyn ReferenceSequenceFile>>,
        chains: BTreeMap<String, PathBuf>,
    ) -> Self {
        Self {
            target_build: target.to_owned(),
            references,
            chains,
            unsupported: BTreeSet::new(),
            strand_defined: true,
        }
    }

    pub fn createRecord(&mut self, record: &Record) -> NativeResult<Extended> {
        let empty = || Some(String::new());
        let mut r = Extended::from_record(
            record,
            Flag::PASS,
            empty(),
            None,
            empty(),
            empty(),
            empty(),
            empty(),
        )?;
        if record.getChr()? == Record::ILLUMINA_FLAGGED_BAD_CHR || record.getPosition() == 0 {
            r.flag = Some(Flag::ILLUMINA_FLAGGED);
            return Ok(r);
        }
        let build = record.getMajorGenomeBuild();
        if build == self.target_build {
            r.b37Chr = Some(record.getChr()?.to_owned());
            r.b37Pos = Some(record.getPosition());
        } else if self.chains.contains_key(build) {
            self.liftOverToTargetBuild(&mut r, record)?;
            if r.isFail() {
                return Ok(r);
            }
        } else {
            self.unsupported.insert(build.to_owned());
            r.flag = Some(Flag::UNSUPPORTED_GENOME_BUILD);
            return Ok(r);
        }
        self.setReferenceStrand(&mut r)?;
        if !r.isFail() {
            if r.isSnp() {
                self.processSnp(&mut r)?;
            } else {
                self.processIndel(&mut r)?;
            }
        }
        Ok(r)
    }

    fn processSnp(&mut self, r: &mut Extended) -> NativeResult<()> {
        let mut a = substring(r.getSnp(), 1, 2)?;
        let mut b = substring(r.getSnp(), 3, 4)?;
        if r.referenceStrand == Some(Strand::NEGATIVE) {
            a = SequenceUtil::reverseComplement(&a);
            b = SequenceUtil::reverseComplement(&b);
        }
        if r.isAmbiguous() {
            if let Some(probe_b) = r.getAlleleBProbeSeq() {
                let probe_a=r.getAlleleAProbeSeq().ok_or_else(|| exceptions::error("java.lang.NullPointerException", r#"Cannot invoke "String.length()" because the return value of "picard.arrays.illumina.Build37ExtendedIlluminaManifestRecord.getAlleleAProbeSeq()" is null"#))?;
                let last_a = substring(probe_a, length(probe_a) - 1, length(probe_a))?;
                Self::validateThatSequenceOnlyContainsACGTCharacters(
                    &format!("AlleleAProbeSeq for record: {r}"),
                    &last_a,
                )?;
                let last_b = substring(probe_b, length(probe_b) - 1, length(probe_b))?;
                Self::validateThatSequenceOnlyContainsACGTCharacters(
                    &format!("AlleleBProbeSeq for record: {r}"),
                    &last_b,
                )?;
                if last_a != a && last_b != b && r.referenceStrand == Some(Strand::POSITIVE) {
                    a = last_a;
                    b = last_b;
                }
            } else {
                r.flag = Some(Flag::MISSING_ALLELE_B_PROBESEQ);
                log().warnLazy(|| format!("Error in processSnp.  Record:{r}"));
                log().warn(["  Ambiguous probe without alleleBProbeSeq"]);
            }
        }
        r.snpAlleleA = Some(a);
        r.snpAlleleB = Some(b);
        let (chr, p) = site(r)?;
        // Picard still reads the reference after flagging a missing probe.
        r.snpRefAllele = Some(self.getSequenceAt(None, chr, p, p)?);
        Ok(())
    }

    fn setReferenceStrand(&mut self, r: &mut Extended) -> NativeResult<()> {
        if r.referenceStrand.is_some() {
            return Ok(());
        }
        r.referenceStrand = Some(r.getRefStrand());
        if r.referenceStrand != Some(Strand::NONE) {
            return Ok(());
        }
        self.strand_defined = false;
        if r.isSnp() {
            let probe = if r.isAmbiguous() {
                let original = r.getAlleleAProbeSeq().ok_or_else(|| {
                    exceptions::error(
                        "java.lang.NullPointerException",
                        r#"Cannot invoke "String.length()" because "probeSeq" is null"#,
                    )
                })?;
                substring(original, 0, length(original) - 1)?
            } else {
                r.getAlleleAProbeSeq().ok_or_else(null_sequence)?.to_owned()
            };
            Self::validateThatSequenceOnlyContainsACGTCharacters(
                &format!("AlleleAProbeSeq for record: {r}"),
                &probe,
            )?;
            let (chr, p) = site(r)?;
            let n = length(&probe);
            let forward = self.getSequenceAt(None, chr, p.wrapping_sub(n), p.wrapping_sub(1))?;
            let reverse = SequenceUtil::reverseComplement(&self.getSequenceAt(
                None,
                chr,
                p.wrapping_add(1),
                p.wrapping_add(n),
            )?);
            if forward == probe {
                r.referenceStrand = Some(Strand::POSITIVE);
            } else if reverse == probe {
                r.referenceStrand = Some(Strand::NEGATIVE);
            } else {
                r.flag = Some(Flag::PROBE_SEQUENCE_MISMATCH);
                log().warnLazy(|| format!("Error in getStrand.  Record:{r}"));
                log().warn(["  Couldn't find alleleAProbeSeq in reference"]);
                log().debug(["  AlleleAProbeSeq: ", &probe]);
                log().debug(["  Reference:       ", &forward]);
                log().debug(["  Reverse Ref:     ", &reverse]);
            }
        } else {
            r.referenceStrand = Some(match r.getIlmnStrand() {
                IlluminaStrand::PLUS => Strand::POSITIVE,
                IlluminaStrand::MINUS => Strand::NEGATIVE,
                v => {
                    return Err(exceptions::error(
                        "picard.PicardException",
                        format!("Unexpected value for Illumina Strand: {v}"),
                    )
                    .into());
                }
            });
        }
        Ok(())
    }

    fn processIndel(&mut self, r: &mut Extended) -> NativeResult<()> {
        if r.isSnp() {
            return Err(
                exceptions::error("picard.PicardException", "This shouldn't happen").into(),
            );
        }
        let [left, before, variant, right] =
            Self::parseSourceSeq(r.getSourceSeq().ok_or_else(null_sequence)?)?;
        if before != "-" {
            return Err(exceptions::error(
                "picard.PicardException",
                format!("Unexpected allele '-' Record: {r}"),
            )
            .into());
        }
        let (mut left, mut variant, mut right) = (
            left.to_ascii_uppercase(),
            variant.to_ascii_uppercase(),
            right.to_ascii_uppercase(),
        );
        Self::validateThatSequenceOnlyContainsACGTCharacters(
            &format!("Indel sequence for record: {r}"),
            &variant,
        )?;
        if (r.getSourceStrand() == r.getIlmnStrand())
            != (r.referenceStrand == Some(Strand::POSITIVE))
        {
            (left, right) = (
                SequenceUtil::reverseComplement(&right),
                SequenceUtil::reverseComplement(&left),
            );
            variant = SequenceUtil::reverseComplement(&variant);
        }
        let (insertion, deletion) =
            self.calculateIsInsertionOrDeletion(r, &left, &variant, &right)?;
        if !insertion && !deletion {
            r.flag = Some(Flag::INDEL_NOT_FOUND);
            log().warnLazy(|| format!("Error in processIndel.  Record: {r}"));
            log().warn(["  Couldn't find source sequence with or without variant in reference"]);
            return Ok(());
        }
        if insertion && deletion {
            r.flag = Some(Flag::INDEL_CONFLICT);
            log().warnLazy(|| format!("Error in processIndel.  Record: {r}"));
            log().warn([
                "  Conflict.  Both source sequence with and without variation found in reference",
            ]);
            return Ok(());
        }
        if deletion {
            r.b37Pos = r.b37Pos.map(|p| p.wrapping_sub(1));
        }
        let (chr, p) = site(r)?;
        let base = self.getSequenceAt(None, chr, p, p)?;
        let extended = format!("{base}{variant}");
        r.snpRefAllele = Some(if deletion {
            extended.clone()
        } else {
            base.clone()
        });
        let (a, b) = if r.getSnp() == "[I/D]" {
            (extended, base)
        } else {
            (base, extended)
        };
        r.snpAlleleA = Some(a);
        r.snpAlleleB = Some(b);
        Ok(())
    }

    fn calculateIsInsertionOrDeletion(
        &mut self,
        r: &Extended,
        five: &str,
        indel: &str,
        three: &str,
    ) -> NativeResult<(bool, bool)> {
        let (left, right) = Self::illuminaLeftShift(five, indel, three)?;
        let (chr, p) = site(r)?;
        let n = length(indel);
        let after = p.wrapping_add(n);
        let before = p.wrapping_sub(length(&left));
        let matched = indel == self.getSequenceAt(None, chr, p, after.wrapping_sub(1))?;
        let l = self.getSequenceAt(None, chr, before, p.wrapping_sub(1))?;
        let h = self.getSequenceAt(
            None,
            chr,
            after,
            after.wrapping_add(length(&right)).wrapping_sub(1),
        )?;
        let deletion = Self::calculateIsDeletion(&left, &right, matched, &l, indel, &h)?;
        let l = self.getSequenceAt(None, chr, before.wrapping_add(1), p)?;
        let h = self.getSequenceAt(None, chr, p.wrapping_add(1), p.wrapping_add(length(&right)))?;
        let insertion = Self::calculateIsInsertion(&left, &right, &l, indel, &h)?;
        Ok((
            insertion.0 > deletion.0 && insertion.1 >= 1,
            matched && deletion.0 > insertion.0 && deletion.1 >= 1,
        ))
    }

    pub fn calculateIsDeletion(
        five: &str,
        three: &str,
        matched: bool,
        genomic_five: &str,
        indel: &str,
        genomic_three: &str,
    ) -> NativeResult<(f64, i32)> {
        // Both left shifts can fail even if the reference allele did not match.
        let (left, right) = Self::illuminaLeftShift(genomic_five, indel, genomic_three)?;
        let suffix = Self::commonSuffixLength(&left, five);
        let prefix = Self::commonPrefixLength(&right, three);
        let n = length(indel);
        let max = length(genomic_five)
            .min(length(five))
            .wrapping_add(length(genomic_three).min(length(three)))
            .wrapping_add(n);
        let score = if matched {
            f64::from(prefix.wrapping_add(suffix).wrapping_add(n)) / f64::from(max)
        } else {
            0.0
        };
        Ok((score, prefix.min(suffix)))
    }

    pub fn calculateIsInsertion(
        five: &str,
        three: &str,
        genomic_five: &str,
        indel: &str,
        genomic_three: &str,
    ) -> NativeResult<(f64, i32)> {
        let (left, right) = Self::illuminaLeftShift(genomic_five, indel, genomic_three)?;
        let suffix = Self::commonSuffixLength(&left, five);
        let prefix = Self::commonPrefixLength(&right, three);
        let max = length(genomic_five)
            .min(length(five))
            .wrapping_add(length(genomic_three).min(length(three)));
        Ok((
            f64::from(suffix.wrapping_add(prefix)) / f64::from(max),
            prefix.min(suffix),
        ))
    }

    /// The calling indel path validates that the allele is nonempty. All
    /// shifted bases are contiguous in the original left context.
    pub fn illuminaLeftShift(
        five: &str,
        indel: &str,
        three: &str,
    ) -> NativeResult<(String, String)> {
        let mut left = five;
        while let Some(shorter) = left.strip_suffix(indel) {
            left = shorter;
        }
        let n = length(indel);
        loop {
            // Picard calls charAt before checking whether the base repeats.
            let last = left.chars().next_back().ok_or_else(|| {
                exceptions::error(
                    "java.lang.StringIndexOutOfBoundsException",
                    "String index out of range: -1",
                )
            })?;
            let unit = *last.encode_utf16(&mut [0; 2]).last().unwrap();
            if !indel.encode_utf16().eq(string_utils::repeat(unit, n)) {
                break;
            }
            left = &left[..left.len() - last.len_utf8()];
        }
        Ok((left.to_owned(), format!("{}{three}", &five[left.len()..])))
    }

    pub fn commonPrefixLength(a: &str, b: &str) -> i32 {
        if string_utils::is_empty(Some(a)) || string_utils::is_empty(Some(b)) {
            return 0;
        }
        a.encode_utf16()
            .zip(b.encode_utf16())
            .take_while(|(x, y)| x == y)
            .count() as i32
    }

    pub fn commonSuffixLength(a: &str, b: &str) -> i32 {
        if string_utils::is_empty(Some(a)) || string_utils::is_empty(Some(b)) {
            return 0;
        }
        if a.is_ascii() && b.is_ascii() {
            return a
                .bytes()
                .rev()
                .zip(b.bytes().rev())
                .take_while(|(x, y)| x == y)
                .count() as i32;
        }
        let a = a.encode_utf16().collect::<Vec<_>>();
        let b = b.encode_utf16().collect::<Vec<_>>();
        a.iter()
            .rev()
            .zip(b.iter().rev())
            .take_while(|(x, y)| x == y)
            .count() as i32
    }

    /// Match the first occurrence anywhere in the source, including a
    /// possibly empty run of IUPAC characters on either side.
    pub fn parseSourceSeq(source: &str) -> NativeResult<[&str; 4]> {
        let iupac = |c: char| Self::IUPAC_NUCLEOTIDE_CODES.contains(c);
        let acgt = |c: char| Self::ACGT_CODES.contains(c);
        for (i, _) in source.match_indices('[') {
            let tail = &source[i + 1..];
            let Some(before) = tail.get(..1) else {
                continue;
            };
            if before != "-" && !Self::ACGT_CODES.contains(before) {
                continue;
            }
            let Some(alleles) = tail[1..].strip_prefix('/') else {
                continue;
            };
            let stop = alleles.find(|c| !acgt(c)).unwrap_or(alleles.len());
            let Some(after) = alleles[stop..].strip_prefix(']') else {
                continue;
            };
            let left = source[..i].rsplit(|c| !iupac(c)).next().unwrap_or_default();
            let right = after.split(|c| !iupac(c)).next().unwrap_or_default();
            return Ok([left, before, &alleles[..stop], right]);
        }
        Err(exceptions::error(
            "picard.PicardException",
            format!("Could not find the pattern V[W/X]Y in the SourceSeq: {source}"),
        )
        .into())
    }

    pub fn validateThatSequenceOnlyContainsACGTCharacters(
        description: &str,
        sequence: &str,
    ) -> NativeResult<()> {
        // Java's $ also matches immediately before a single final line terminator.
        let core = sequence
            .strip_suffix("\r\n")
            .or_else(|| sequence.strip_suffix(['\n', '\r', '\u{85}', '\u{2028}', '\u{2029}']))
            .unwrap_or(sequence);
        if core.is_empty()
            || !core
                .bytes()
                .all(|b| Self::ACGT_CODES.as_bytes().contains(&b))
        {
            return Err(exceptions::error(
                "picard.PicardException",
                format!("{description} contains non-ACGT character(s)"),
            )
            .into());
        }
        Ok(())
    }

    fn liftOverToTargetBuild(&mut self, r: &mut Extended, record: &Record) -> NativeResult<()> {
        let build = record.getMajorGenomeBuild();
        let lift = LiftOver::new(&self.chains[build])?;
        let position = record.getPosition();
        let interval = Interval::new(record.getChr()?, position, position);
        let result = lift.liftOver(&interval)?;
        if let Some(target) = &result {
            let chr = target.getContig().ok_or_else(|| {
                exceptions::error("java.lang.NullPointerException", "target contig")
            })?;
            let p = target.getStart();
            r.b37Chr = Some(chr.to_owned());
            r.b37Pos = Some(p);
            let original = self.getSequenceAt(Some(build), record.getChr()?, position, position)?;
            let mapped = self.getSequenceAt(None, chr, p, p)?;
            // A reverse chain does not trigger a complement here. Mismatches
            // retain both of the mapped coordinates when the flag is set.
            if original == mapped {
                log().debugLazy(|| format!("Lifted over record {r}"));
                log().debugLazy(||format!(" From build {build} chr={}, position={position} To build {} chr={chr}, position={p}",record.getChr().unwrap_or("null"),self.target_build));
                return Ok(());
            }
        }
        r.flag = Some(Flag::LIFTOVER_FAILED);
        log().errorLazy(|| format!("Liftover failed for record: {r}"));
        if result.is_some() {
            log().error([
                " Sequence at lifted over position does not match that at original position",
            ]);
        }
        Ok(())
    }

    pub fn getUnsupportedBuilds(&self) -> &BTreeSet<String> {
        &self.unsupported
    }

    pub fn isRefStrandDefinedInManifest(&self) -> bool {
        self.strand_defined
    }

    fn getSequenceAt(
        &mut self,
        build: Option<&str>,
        chr: &str,
        start: i32,
        end: i32,
    ) -> NativeResult<String> {
        let reader=self.references.get_mut(build.unwrap_or(&self.target_build)).ok_or_else(|| exceptions::error("java.lang.NullPointerException", r#"Cannot invoke "htsjdk.samtools.reference.ReferenceSequenceFile.getSequenceDictionary()?" because "refFile" is null"#))?;
        let dict=reader.getSequenceDictionary()?.ok_or_else(|| exceptions::error("java.lang.NullPointerException", r#"Cannot invoke "htsjdk.samtools.SAMSequenceDictionary.getSequence(String)" because the return value of "htsjdk.samtools.reference.ReferenceSequenceFile.getSequenceDictionary()?" is null"#))?;
        let n=dict.getSequence(chr).ok_or_else(|| exceptions::error("java.lang.NullPointerException", r#"Cannot invoke "htsjdk.samtools.SAMSequenceRecord.getSequenceLength()" because the return value of "htsjdk.samtools.SAMSequenceDictionary.getSequence(String)" is null"#))?.getSequenceLength();
        let stop = end.min(n);
        let part = reader
            .getSubsequenceAt(chr, i64::from(start), i64::from(stop))?
            .ok_or_else(|| exceptions::error("java.lang.NullPointerException", r#"Cannot invoke "htsjdk.samtools.reference.ReferenceSequence.getBases()" because the return value of "htsjdk.samtools.reference.ReferenceSequenceFile.getSubsequenceAt(String, long, long)" is null"#))?;
        Ok(decode_utf8(part.getBases()).to_uppercase())
    }
}

#[cfg(test)]
mod tests {
    use super::Build37ExtendedIlluminaManifestRecordCreator as Creator;
    #[test]
    fn left_context_exhaustion_throws_even_on_unmatched_deletion() {
        let failure = Creator::calculateIsDeletion("TT", "GT", false, "TT", "T", "AG").unwrap_err();
        assert_eq!(
            failure.to_string(),
            "java.lang.StringIndexOutOfBoundsException: String index out of range: -1"
        );
        assert_eq!(
            Creator::illuminaLeftShift("CAAAAA", "AA", "TT").unwrap(),
            ("C".into(), "AAAAATT".into())
        );
    }
    #[test]
    fn scores_use_the_unshifted_denominator() {
        let result = Creator::calculateIsInsertion("AC", "TTGT", "CTT", "T", "GT").unwrap();
        assert_eq!(result, (1.25, 1));
        assert!(
            Creator::calculateIsInsertion("", "", "G", "T", "")
                .unwrap()
                .0
                .is_nan()
        );
    }
    #[test]
    fn source_search_and_final_terminator() {
        assert_eq!(
            Creator::parseSourceSeq("x-[BAD]!Ny[-/aT]Ac_X").unwrap(),
            ["Ny", "-", "aT", "Ac"]
        );
        assert!(Creator::validateThatSequenceOnlyContainsACGTCharacters("probe", "AA\r\n").is_ok());
        assert!(
            Creator::validateThatSequenceOnlyContainsACGTCharacters("probe", "AA\n\n").is_err()
        );
        assert_eq!(Creator::commonPrefixLength("🦀", "🦞"), 1);
    }
}
