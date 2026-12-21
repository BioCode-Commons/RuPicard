//! Port of picard/vcf/LiftoverVcf.java (owner: T23).
#![allow(non_snake_case)]

use super::vcf_format_converter::{VariantOutput, open_variant_reader};
use crate::picard::{
    cmdline::command_line_program::{NativeResult, check_files},
    util::liftover_utils::{LiftoverUtils, target_bases},
};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMSequenceDictionary, SamReaderFactory, ValidationStringency,
        liftover::LiftOver,
        reference::{ReferenceSequence, ReferenceSequenceFileWalker},
        util::{IOUtil, Interval, SortingCollection, SortingError},
    },
    variant::{
        variantcontext::{
            VariantContext, VariantContextBuilder,
            writer::{Options, VariantContextWriterBuilder},
        },
        vcf::{
            VCFFilterHeaderLine, VCFHeader, VCFHeaderLine, VCFHeaderLineCount, VCFHeaderLineError,
            VCFHeaderLineType as Type, VCFInfoHeaderLine, VCFReader, VCFRecordCodec,
        },
    },
};
use std::{
    cell::Cell,
    collections::{BTreeMap, HashMap},
    fmt::Write,
    fs,
    path::{Path, PathBuf},
    rc::Rc,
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
    pub max_records_in_ram: i32,
    pub tmp_dirs: &'a [String],
}

pub struct ReferenceArguments<'a>(&'a str);
impl<'a> ReferenceArguments<'a> {
    pub fn getReferenceFile(&self) -> &'a str {
        self.0
    }
}

// File.toURI uses a single slash after the scheme and retains dot components.
fn reference_uri(path: &str) -> NativeResult<String> {
    let file = Path::new(path);
    let mut absolute = if file.is_absolute() {
        PathBuf::from("/")
    } else {
        std::env::current_dir()?
    };
    for part in path.split('/').filter(|part| !part.is_empty()) {
        absolute.push(part);
    }
    let mut uri = String::from("file:");
    for ch in absolute.to_string_lossy().chars() {
        if ch.is_ascii_alphanumeric()
            || "-_.!~*'();/:@&=+$,".contains(ch)
            || (!ch.is_ascii() && !ch.is_control() && !ch.is_whitespace())
        {
            uri.push(ch);
        } else {
            for byte in ch.encode_utf8(&mut [0; 4]).bytes() {
                write!(uri, "%{byte:02X}")?;
            }
        }
    }
    Ok(uri)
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

type Compare = Box<dyn Fn(&VariantContext, &VariantContext) -> i32>;
struct Sorter {
    records: SortingCollection<VariantContext, VCFRecordCodec, Compare>,
    failure: Rc<Cell<Option<VCFHeaderLineError>>>,
}

fn checked<T>(
    failure: &Cell<Option<VCFHeaderLineError>>,
    result: Result<T, SortingError>,
) -> NativeResult<T> {
    if let Some(error) = failure.take() {
        return Err(error.into());
    }
    Ok(result?)
}

impl Sorter {
    fn new(job: &LiftoverVcf<'_>, header: Arc<VCFHeader>) -> NativeResult<Self> {
        let allow = job.allow_missing_fields
            || SamReaderFactory::makeDefault().validationStringency()
                != ValidationStringency::STRICT;
        let codec = VCFRecordCodec::withMissingFields(Arc::clone(&header), allow)?;
        let order = header.getVCFRecordComparator()?;
        let failure = Rc::new(Cell::new(None));
        let reported = Rc::clone(&failure);
        let compare: Compare = Box::new(move |a, b| {
            order.compare(a, b).unwrap_or_else(|err| {
                reported.set(Some(err));
                0
            })
        });
        let dirs = if job.tmp_dirs.is_empty() {
            vec![IOUtil::getDefaultTmpDir()]
        } else {
            job.tmp_dirs.iter().map(PathBuf::from).collect()
        };
        for d in &dirs {
            let _ = fs::create_dir_all(d);
        }
        let records =
            SortingCollection::newInstanceFromPaths(codec, compare, job.max_records_in_ram, dirs)?;
        Ok(Self { records, failure })
    }
    fn write(mut self, writer: &mut VariantOutput) -> NativeResult<()> {
        checked(&self.failure, self.records.doneAdding())?;
        for row in checked(&self.failure, self.records.iterator())? {
            writer.add(checked(&self.failure, row)?)?;
        }
        self.records.cleanup();
        Ok(())
    }
}

struct Outputs {
    accepted: VariantOutput,
    rejected: VariantOutput,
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
            &reference_uri(reference)?,
        )?);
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
        let mut good = VariantOutput::build(&mut builder, job.output)?;
        good.writeHeader(&header)?;
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setOutputFile(job.reject)?
            .unsetOption(Options::INDEX_ON_THE_FLY)
            .modifyOption(
                Options::ALLOW_MISSING_FIELDS_IN_HEADER,
                job.allow_missing_fields,
            );
        let mut bad = VariantOutput::build(&mut builder, job.reject)?;
        bad.writeHeader(&rejected(input.clone())?)?;
        let sorter = if job.disable_sort {
            None
        } else {
            Some(Sorter::new(job, header)?)
        };
        Ok(Self {
            accepted: good,
            rejected: bad,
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

    fn report(&self, recover: bool) {
        eprintln!("Processed {} variants.", self.total);
        eprintln!("{} variants failed to liftover.", self.failed);
        eprintln!(
            "{} variants lifted over but had mismatching reference alleles after lift over.",
            self.mismatch
        );
        eprintln!(
            "{:.4}% of variants were not successfully lifted over and written to the output.",
            100.0 * (self.failed + self.mismatch) as f64 / self.total as f64
        );
        let names = self
            .source
            .keys()
            .chain(self.rejects.keys())
            .collect::<std::collections::BTreeSet<_>>();
        eprintln!("liftover success by source contig:");
        for name in names {
            let ok = self.source.get(name).copied().unwrap_or_default();
            let n = ok + self.rejects.get(name).copied().unwrap_or_default();
            eprintln!("{name}: {ok} / {n} ({:.4}%)", 100.0 * ok as f64 / n as f64);
        }
        eprintln!("lifted variants by target contig:");
        for (name, count) in &self.dest {
            eprintln!("{name}: {count}");
        }
        if self.dest.is_empty() {
            eprintln!("no successfully lifted variants");
        }
        if recover {
            eprintln!(
                "{} variants were lifted by swapping REF/ALT alleles.",
                self.swapped
            );
        } else {
            eprintln!(
                "{} variants with a swapped REF/ALT were identified, but were not recovered.",
                self.swapped
            );
        }
    }
}

impl<'a> LiftoverVcf<'a> {
    pub fn makeReferenceArgumentCollection(&self) -> ReferenceArguments<'a> {
        ReferenceArguments(self.reference)
    }

    pub fn doWork(&self) -> NativeResult<i32> {
        let reference = self.makeReferenceArgumentCollection().getReferenceFile();
        let paths = [self.input, reference, self.chain];
        check_files(&paths, Some(self.output))?;
        check_files(&paths, Some(self.reject))?;
        if self.create_index && self.disable_sort {
            eprintln!("CREATE_INDEX=true and DISABLE_SORT=true are mutually exclusive.");
            return Ok(1);
        }
        let mut chain = LiftOver::new(self.chain)?;
        chain.setShouldLogFailedIntervalsBelowThreshold(self.log_failed_intervals);
        let mut reader = open_variant_reader(self.input, false)?;
        let mut walker = ReferenceSequenceFileWalker::fromFile(reference)?;
        let Some(dict) = walker.getSequenceDictionary().cloned() else {
            eprintln!(
                "Reference {} must have an associated Dictionary .dict file in the same directory.",
                std::path::absolute(reference)?.display()
            );
            return Ok(1);
        };
        let mut references = HashMap::new();
        for rec in dict.getSequences() {
            let seq = walker.get(rec.getSequenceIndex())?;
            references.insert(
                rec.getSequenceName().unwrap_or_default().to_owned(),
                ReferenceSequence::new(
                    seq.getName(),
                    rec.getSequenceIndex(),
                    seq.getBases().to_vec(),
                ),
            );
        }
        walker.close()?;
        drop(walker);
        let mut out = Outputs::open(self, reader.getFileHeader(), &dict, reference)?;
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
                eprintln!(
                    "Encountered a contig, {contig} that is not part of the target reference."
                );
                if !self.warn_on_missing_contig {
                    return Ok(1);
                }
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
        }
        out.report(self.recover_swapped);
        out.rejected.close()?;
        reader.close()?;
        if let Some(sorter) = out.sorter {
            sorter.write(&mut out.accepted)?;
        }
        out.accepted.close()?;
        Ok(0)
    }

    fn rejectVariant(out: &mut Outputs, ctx: &VariantContext, reason: &str) -> NativeResult<()> {
        out.rejected.add(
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
            checked(&sorter.failure, sorter.records.add(to_add))?;
        } else {
            out.accepted.add(to_add)?;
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
            return Err(format!("java.lang.IllegalStateException: The contig of the VariantContext, {} doesnt match the ReferenceSequence: {}",vc.getContig(),seq.getName()).into());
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
        out.rejected.add(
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
