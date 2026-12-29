//! Port of picard/vcf/LiftoverVcf.java (owner: T23).
#![allow(non_snake_case)]

use super::{sort_vcf::Sorter, vcf_format_converter::open_variant_reader};
use crate::helpers::paths::absolute_path;
use crate::helpers::progress::position_logger;
use crate::helpers::{exceptions, lifecycle};
use crate::picard::{
    cmdline::command_line_program::{
        NativeResult, OutputFiles, check_files, check_files_read_before,
    },
    util::liftover_utils::{LiftoverUtils, target_bases},
};
use ruhtsjdk::htsjdk::samtools::util::{Log, LogLevel};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMSequenceDictionary, SamReaderFactory, ValidationStringency,
        liftover::LiftOver,
        reference::{ReferenceSequence, ReferenceSequenceFileWalker},
        util::{IOUtil, Interval},
    },
    variant::{
        variantcontext::{
            VariantContext, VariantContextBuilder,
            writer::{Options, VariantContextWriter, VariantContextWriterBuilder},
        },
        vcf::{
            VCFFilterHeaderLine, VCFHeader, VCFHeaderLine, VCFHeaderLineCount,
            VCFHeaderLineType as Type, VCFInfoHeaderLine, VCFReader,
        },
    },
};
use rupicard_jdk::java::io::file::file_uri;
use rupicard_jdk::java::text::decimal_format::{self, with_pattern};
use std::{
    collections::{BTreeMap, HashMap},
    sync::Arc,
};

pub const ORIGINAL_CONTIG: &str = "OriginalContig";
pub const ORIGINAL_START: &str = "OriginalStart";
pub const ORIGINAL_ALLELES: &str = "OriginalAlleles";
const NO_TARGET: &str = "NoTarget";
const CANNOT_LIFT: &str = "CannotLiftOver";
const REF_MISMATCH: &str = "MismatchedRefAllele";
const STRADDLES: &str = "IndelStraddlesMultipleIntervals";

pub struct LiftoverVcf<'a> {
    pub input: &'a str,
    pub reference: &'a str,
    pub chain: &'a str,
    pub output: &'a str,
    pub reject: &'a str,
    pub warn_on_missing_contig: bool,
    pub log_failed_intervals: bool,
    pub write_original_position: bool,
    pub write_original_alleles: bool,
    pub min_match: f64,
    pub allow_missing_fields: bool,
    pub recover_swapped: bool,
    pub tags_to_reverse: Vec<String>,
    pub tags_to_drop: Vec<String>,
    pub disable_sort: bool,
    pub create_index: bool,
    /// Used only to sort the records.
    pub max_records_in_ram: Option<i32>,
    pub tmp_dirs: &'a [String],
}

pub struct ReferenceArguments<'a>(&'a str);
impl<'a> ReferenceArguments<'a> {
    pub fn getReferenceFile(&self) -> &'a str {
        self.0
    }
}

fn accepted(
    header: &VCFHeader,
    dict: &SAMSequenceDictionary,
    position: bool,
    uri: &str,
) -> NativeResult<VCFHeader> {
    let meta = header
        .getMetaDataInInputOrder()
        .into_iter()
        .filter(|l| l.getKey() != "reference");
    let mut h = VCFHeader::fromMetaDataAndSamples(
        meta,
        header.getSampleNamesInOrder().unwrap_or_default().to_vec(),
    )?;
    h.setSequenceDictionary(dict)?;
    if position {
        h.addMetaDataLine(VCFInfoHeaderLine::new(
            ORIGINAL_CONTIG,
            1,
            Type::String,
            "The name of the source contig/chromosome prior to liftover.",
        )?);
        h.addMetaDataLine(VCFInfoHeaderLine::new(
            ORIGINAL_START,
            1,
            Type::String,
            "The position of the variant on the source contig prior to liftover.",
        )?);
        h.addMetaDataLine(VCFInfoHeaderLine::new(ORIGINAL_ALLELES,VCFHeaderLineCount::R,Type::String,"A list of the original alleles (including REF) of the variant prior to liftover.  If the alleles were not changed during liftover, this attribute will be omitted.")?);
    }
    h.addMetaDataLine(VCFInfoHeaderLine::new(LiftoverUtils::SWAPPED_ALLELES,0,Type::Flag,concat!(
        "The REF and the ALT alleles have been swapped in liftover due to changes in the reference. ",
        "It is possible that not all INFO annotations reflect this swap, and in the genotypes, ",
        "only the GT, PL, and AD fields have been modified. You should check the TAGS_TO_REVERSE parameter that was used ",
        "during the LiftOver to be sure."))?);
    h.addMetaDataLine(VCFInfoHeaderLine::new(LiftoverUtils::REV_COMPED_ALLELES,0,Type::Flag,"The REF and the ALT alleles have been reverse complemented in liftover since the mapping from the previous reference to the current one was on the negative strand.")?);
    h.addMetaDataLine(VCFHeaderLine::new("reference", uri)?);
    Ok(h)
}
fn rejected(mut h: VCFHeader) -> NativeResult<VCFHeader> {
    for (id, desc) in [
        (
            CANNOT_LIFT,
            "Liftover of a variant that needed reverse-complementing failed for unknown reasons.",
        ),
        (
            NO_TARGET,
            "Variant could not be lifted between genome builds.",
        ),
        (
            REF_MISMATCH,
            "Reference allele does not match reference genome sequence after liftover.",
        ),
        (
            STRADDLES,
            "Reference allele in Indel is straddling multiple intervals in the chain, and so the results are not well defined.",
        ),
    ] {
        h.addMetaDataLine(VCFFilterHeaderLine::new(id, desc)?);
    }
    h.addMetaDataLine(VCFInfoHeaderLine::new("AttemptedLocus",1,Type::String,"The locus of the variant in the TARGET prior to failing due to reference allele mismatching to the target reference.")?);
    h.addMetaDataLine(VCFInfoHeaderLine::new("AttemptedAlleles",1,Type::String,"The alleles of the variant in the TARGET prior to failing due to reference allele mismatching to the target reference.")?);
    Ok(h)
}

/// The last loop of `doWork`.
fn write_sorted(mut sorter: Sorter, writer: &mut dyn VariantContextWriter) -> NativeResult<()> {
    let done = sorter.records.doneAdding();
    sorter.checked(done)?;
    let log = lifecycle::log("LiftoverVcf");
    let mut progress = position_logger("LiftoverVcf", 1_000_000, "written", "records");
    log.info(["Writing out sorted records to final VCF."]);
    for row in sorter.iterator()? {
        let context = row?;
        let place = progress.place(&context);
        writer.add(context)?;
        place.record();
    }
    sorter.records.cleanup();
    Ok(())
}

struct Outputs {
    accepted: Box<dyn VariantContextWriter>,
    rejected: Box<dyn VariantContextWriter>,
    /// Both writers have one file.
    shared: bool,
    sorter: Option<Sorter>,
    failed: i64,
    mismatch: i64,
    swapped: i64,
    total: i64,
    rejects: BTreeMap<String, i64>,
    source: BTreeMap<String, i64>,
    dest: BTreeMap<String, i64>,
}

impl Outputs {
    fn open(
        job: &LiftoverVcf<'_>,
        input: &VCFHeader,
        dict: &SAMSequenceDictionary,
        reference: &str,
    ) -> NativeResult<Self> {
        let header = Arc::new(accepted(
            input,
            dict,
            job.write_original_position,
            &file_uri(reference.as_ref())?,
        )?);
        let mut files = OutputFiles::default();
        files.add(job.output);
        let mut builder = VariantContextWriterBuilder::new();
        // Picard enables indexing for all sorted output, even with CREATE_INDEX=false.
        builder
            .modifyOption(
                Options::ALLOW_MISSING_FIELDS_IN_HEADER,
                job.allow_missing_fields,
            )
            .modifyOption(Options::INDEX_ON_THE_FLY, !job.disable_sort)
            .setOutputFile(job.output)?
            .setReferenceDictionary(Some(dict.clone()));
        let mut good = builder.build()?;
        good.writeHeader(&header)?;
        files.add(job.reject);
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setOutputFile(job.reject)?
            .unsetOption(Options::INDEX_ON_THE_FLY)
            .modifyOption(
                Options::ALLOW_MISSING_FIELDS_IN_HEADER,
                job.allow_missing_fields,
            );
        let mut bad = builder.build()?;
        // The copy constructor of VCFHeader drops the version, so VCF 4.3 input is written as 4.2.
        bad.writeHeader(&rejected(VCFHeader::copy(input))?)?;
        let log = lifecycle::log("LiftoverVcf");
        let sorter = if job.disable_sort {
            log.info([
                "Lifting variants over and writing the output file. Variants will not be sorted.",
            ]);
            None
        } else {
            log.info(["Lifting variants over and sorting (not yet writing the output file.)"]);
            let allow_missing = job.allow_missing_fields
                || SamReaderFactory::makeDefault().validationStringency()
                    != ValidationStringency::STRICT;
            let max_records = job.max_records_in_ram;
            Some(Sorter::new(
                &header,
                allow_missing,
                max_records,
                job.tmp_dirs,
            )?)
        };
        Ok(Self {
            accepted: good,
            rejected: bad,
            shared: files.is_shared(),
            sorter,
            failed: 0,
            mismatch: 0,
            swapped: 0,
            total: 0,
            rejects: BTreeMap::new(),
            source: BTreeMap::new(),
            dest: BTreeMap::new(),
        })
    }

    fn accept(&mut self, variant: VariantContext) -> NativeResult<()> {
        self.accepted.add(variant)?;
        if self.shared {
            self.accepted.settle()?;
        }
        Ok(())
    }
    fn reject(&mut self, variant: VariantContext) -> NativeResult<()> {
        self.rejected.add(variant)?;
        if self.shared {
            self.rejected.settle()?;
        }
        Ok(())
    }

    fn report(&self, recover: bool) {
        let log = lifecycle::log("LiftoverVcf");
        if Log::isEnabled(LogLevel::INFO) {
            let format = with_pattern("0.0000%");
            let percentage = |rate| decimal_format::format(&format, rate);
            log.info([format!("Processed {} variants.", self.total)]);
            log.info([format!("{} variants failed to liftover.", self.failed)]);
            log.info([format!(
                "{} variants lifted over but had mismatching reference alleles after lift over.",
                self.mismatch
            )]);
            log.info([format!(
                "{} of variants were not successfully lifted over and written to the output.",
                percentage((self.failed + self.mismatch) as f64 / self.total as f64)
            )]);
            let names = self
                .source
                .keys()
                .chain(self.rejects.keys())
                .collect::<std::collections::BTreeSet<_>>();
            log.info(["liftover success by source contig:"]);
            for name in names {
                let ok = self.source.get(name).copied().unwrap_or_default();
                let n = ok + self.rejects.get(name).copied().unwrap_or_default();
                log.info([format!(
                    "{name}: {ok} / {n} ({})",
                    percentage(ok as f64 / n as f64)
                )]);
            }
            log.info(["lifted variants by target contig:"]);
            for (name, count) in &self.dest {
                log.info([format!("{name}: {count}")]);
            }
            if self.dest.is_empty() {
                log.info(["no successfully lifted variants"]);
            }
            if recover {
                log.info([format!(
                    "{} variants were lifted by swapping REF/ALT alleles.",
                    self.swapped
                )]);
            }
        }
        if !recover {
            log.warnLazy(|| format!("{} variants with a swapped REF/ALT were identified, but were not recovered.  See RECOVER_SWAPPED_REF_ALT and associated caveats.", self.swapped));
        }
    }
}

impl<'a> LiftoverVcf<'a> {
    pub fn makeReferenceArgumentCollection(&self) -> ReferenceArguments<'a> {
        ReferenceArguments(self.reference)
    }

    pub fn doWork(&self) -> NativeResult<i32> {
        let log = lifecycle::log("LiftoverVcf");
        let reference = self.makeReferenceArgumentCollection().getReferenceFile();
        for output in [self.output, self.reject] {
            check_files(&[self.input, reference], Some(output))?;
            check_files_read_before(&[self.chain], output)?;
        }
        if self.create_index && self.disable_sort {
            log.error(["CREATE_INDEX=true and DISABLE_SORT=true are mutually exclusive."]);
            return Ok(1);
        }
        let mut chain = LiftOver::new(self.chain)?;
        chain.setShouldLogFailedIntervalsBelowThreshold(self.log_failed_intervals);
        let mut reader = open_variant_reader(self.input, false)?;
        log.info(["Loading up the target reference genome."]);
        let mut walker = ReferenceSequenceFileWalker::fromFile(IOUtil::absolutePath(reference)?)?;
        let Some(dict) = walker.getSequenceDictionary()?.cloned() else {
            log.error([format!(
                "Reference {} must have an associated Dictionary .dict file in the same directory.",
                absolute_path(reference.as_ref()).display()
            )]);
            return Ok(1);
        };
        let mut references = HashMap::new();
        for rec in dict.getSequences() {
            references.insert(
                rec.getSequenceName().unwrap_or_default().to_owned(),
                walker.takeSequence(rec.getSequenceIndex())?,
            );
        }
        walker.close()?;
        drop(walker);
        let mut out = Outputs::open(self, reader.getFileHeader(), &dict, reference)?;
        let mut progress = position_logger("LiftoverVcf", 1_000_000, "read", "records");
        for row in reader.iterator()? {
            // Preserve the invalid field from the codec as well as the
            // reader's last valid position on a failed look-ahead.
            let ctx = row.map_err(|err| -> Box<dyn std::error::Error> {
                if let Some(cause) = std::error::Error::source(&err) {
                    format!("{err}: {cause}").into()
                } else {
                    err.into()
                }
            })?;
            out.total += 1;
            let label = format!("{}:{}-{}", ctx.getContig(), ctx.getStart(), ctx.getEnd());
            let source = Interval::withStrandAndName(
                ctx.getContig(),
                ctx.getStart(),
                ctx.getEnd(),
                false,
                Some(&label),
            );
            let Some(target) = chain.liftOverWithMinMatch(&source, self.min_match)? else {
                Self::rejectVariant(&mut out, &ctx, NO_TARGET)?;
                continue;
            };
            if ctx.getReference().length() != target.length() {
                Self::rejectVariant(&mut out, &ctx, STRADDLES)?;
                continue;
            }
            let contig = target.getContig().unwrap_or_default();
            let Some(seq) = references.get(contig) else {
                Self::rejectVariant(&mut out, &ctx, NO_TARGET)?;
                let message = || {
                    format!(
                        "Encountered a contig, {contig} that is not part of the target reference."
                    )
                };
                if !self.warn_on_missing_contig {
                    log.errorLazy(message);
                    return Ok(1);
                }
                log.warnLazy(message);
                progress.recordPosition(Some(ctx.getContig()), ctx.getStart());
                continue;
            };
            if let Some(lifted) = LiftoverUtils::liftVariant(
                &ctx,
                Some(&target),
                seq,
                self.write_original_position,
                self.write_original_alleles,
            )? {
                self.tryToAddVariant(&mut out, lifted, seq, &ctx)?;
            } else {
                Self::rejectVariant(&mut out, &ctx, CANNOT_LIFT)?;
            }
            progress.recordPosition(Some(ctx.getContig()), ctx.getStart());
        }
        out.report(self.recover_swapped);
        out.rejected.close()?;
        reader.close()?;
        if let Some(sorter) = out.sorter {
            write_sorted(sorter, &mut out.accepted)?;
        }
        out.accepted.close()?;
        Ok(0)
    }

    fn rejectVariant(out: &mut Outputs, ctx: &VariantContext, reason: &str) -> NativeResult<()> {
        out.reject(
            VariantContextBuilder::fromVariant(ctx)
                .filter(reason)?
                .make()?,
        )?;
        out.failed += 1;
        Self::trackLiftedVariantContig(&mut out.rejects, ctx.getContig());
        Ok(())
    }

    fn trackLiftedVariantContig(map: &mut BTreeMap<String, i64>, contig: &str) {
        if let Some(count) = map.get_mut(contig) {
            *count += 1;
        } else {
            map.insert(contig.to_owned(), 1);
        }
    }

    fn addAndTrack(
        out: &mut Outputs,
        to_add: VariantContext,
        source: &VariantContext,
    ) -> NativeResult<()> {
        Self::trackLiftedVariantContig(&mut out.source, source.getContig());
        Self::trackLiftedVariantContig(&mut out.dest, to_add.getContig());
        if let Some(sorter) = &mut out.sorter {
            sorter.add(to_add)?;
        } else {
            out.accept(to_add)?;
        }
        Ok(())
    }

    fn tryToAddVariant(
        &self,
        out: &mut Outputs,
        vc: VariantContext,
        seq: &ReferenceSequence,
        source: &VariantContext,
    ) -> NativeResult<()> {
        if seq.getName() != vc.getContig() {
            return Err(exceptions::error(
                "java.lang.IllegalStateException",
                format!(
                    "The contig of the VariantContext, {} doesnt match the ReferenceSequence: {}",
                    vc.getContig(),
                    seq.getName()
                ),
            )
            .into());
        }
        let bases = target_bases(seq.getBases(), vc.getStart(), vc.getEnd())?;
        if bases.eq_ignore_ascii_case(vc.getReference().getBases()) {
            return Self::addAndTrack(out, vc, source);
        }
        if vc.isBiallelic()
            && vc.isSNP()
            && bases.eq_ignore_ascii_case(vc.getAlternateAlleles()[0].getBases())
        {
            out.swapped += 1;
            if self.recover_swapped {
                let swapped =
                    LiftoverUtils::swapRefAlt(&vc, &self.tags_to_reverse, &self.tags_to_drop)?;
                return Self::addAndTrack(out, swapped, source);
            }
        }
        let locus = format!("{}:{}-{}", vc.getContig(), vc.getStart(), vc.getEnd());
        let alts = vc
            .getAlternateAlleles()
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(",");
        let alleles = format!("{}->{alts}", vc.getReference());
        out.reject(
            VariantContextBuilder::fromVariant(source)
                .filter(REF_MISMATCH)?
                .attribute("AttemptedLocus", locus)
                .attribute("AttemptedAlleles", alleles)
                .make()?,
        )?;
        out.mismatch += 1;
        Self::trackLiftedVariantContig(&mut out.rejects, source.getContig());
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    /// Alleles that are their own reverse complements stay equal. Picard's BCF writer does not
    /// find them among those of the genotypes, unless the records went through a temporary file.
    /// See KNOWN-CONDITIONS: here the file is written.
    #[test]
    fn bcf_output_of_palindromes_is_written() {
        let folder = std::env::temp_dir().join(format!("liftover-bcf-{}", std::process::id()));
        fs::create_dir_all(&folder).unwrap();
        let path = |name: &str| folder.join(name).to_str().unwrap().to_owned();
        fs::write(path("r.fa"), ">t\nCCCCATCCCC\n").unwrap();
        fs::write(path("r.fa.fai"), "t\t10\t3\t10\t11\n").unwrap();
        fs::write(path("r.dict"), "@HD\tVN:1.5\n@SQ\tSN:t\tLN:10\n").unwrap();
        fs::write(path("c.chain"), "chain 1 c 10 + 0 10 t 10 - 0 10 1\n10\n\n").unwrap();
        let record = "c\t5\t.\tAT\tGC\t.\t.\t.\tGT\t0/1\n";
        let text = "##fileformat=VCFv4.2\n##contig=<ID=c,length=10>\n\
            ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"x\">\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n";
        fs::write(path("in.vcf"), format!("{text}{record}{record}")).unwrap();
        let run = |output: &str, max_records: i32, disable_sort: bool| {
            let folder = [path("")];
            let job = LiftoverVcf {
                input: &path("in.vcf"),
                reference: &path("r.fa"),
                chain: &path("c.chain"),
                output: &path(output),
                reject: &path("reject.vcf"),
                warn_on_missing_contig: false,
                log_failed_intervals: false,
                write_original_position: false,
                write_original_alleles: false,
                min_match: 1.0,
                allow_missing_fields: false,
                recover_swapped: false,
                tags_to_reverse: Vec::new(),
                tags_to_drop: Vec::new(),
                disable_sort,
                create_index: false,
                max_records_in_ram: Some(max_records),
                tmp_dirs: &folder,
            };
            job.doWork().map_err(|e| e.to_string())
        };
        assert_eq!(run("memory.bcf", 100, false), Ok(0));
        assert_eq!(run("unsorted.bcf", 100, true), Ok(0));
        assert_eq!(run("disk.bcf", 1, false), Ok(0));
        let memory = fs::read(path("memory.bcf")).unwrap();
        assert!(memory == fs::read(path("disk.bcf")).unwrap());
        assert_eq!(run("o.vcf", 100, false), Ok(0));
        fs::remove_dir_all(&folder).unwrap();
    }
}
