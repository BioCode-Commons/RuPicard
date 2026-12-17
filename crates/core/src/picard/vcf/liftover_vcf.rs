//! Port of `picard/vcf/LiftoverVcf.java` (owner: T23).

use crate::{
    helpers::{
        hts_records::{common, exception, field},
        hts_vcf::{self, file, read_error, unmapped},
        hts_vcf2::{Progress, output},
        hts_wgs::caps,
    },
    picard::{
        cmdline::command_line_program::{Clp, Program},
        nio::picard_hts_path::PicardHtsPath,
        util::liftover_utils::{lift, target_bases},
    },
};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMSequenceDictionary, liftover::LiftOver, reference::ReferenceSequenceFileWalker,
        util::Interval,
    },
    variant::{
        variantcontext::{VariantContext, VariantContextBuilder},
        vcf::{
            VCFFileReader, VCFFilterHeaderLine, VCFHeader, VCFHeaderLine, VCFHeaderLineCount,
            VCFHeaderLineType as Type, VCFInfoHeaderLine, VCFReader,
        },
    },
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    bytes, functions,
    runtime::{self, Level},
};
use std::collections::BTreeMap;

const CLASS: &str = "picard.vcf.LiftoverVcf";
#[derive(Default)]
pub struct LiftoverVcf;

fn log<T: Transport>(ch: &mut Channel<T>, level: Level, s: &str) -> Result<(), Fault> {
    runtime::log(ch, CLASS, level, None, &[Value::Str(JavaString::of(s))])?;
    ch.flush()
}
fn accepted(
    header: &VCFHeader,
    dict: &SAMSequenceDictionary,
    position: bool,
    uri: &JavaString,
) -> Result<VCFHeader, Fault> {
    let meta = header
        .getMetaDataInInputOrder()
        .into_iter()
        .filter(|l| l.getKey() != "reference");
    let mut h = VCFHeader::fromMetaDataAndSamples(
        meta,
        header.getSampleNamesInOrder().unwrap_or_default().to_vec(),
    )
    .map_err(unmapped)?;
    h.setSequenceDictionary(dict).map_err(unmapped)?;
    if position {
        h.addMetaDataLine(
            VCFInfoHeaderLine::new(
                "OriginalContig",
                1,
                Type::String,
                "The name of the source contig/chromosome prior to liftover.",
            )
            .map_err(unmapped)?,
        );
        h.addMetaDataLine(
            VCFInfoHeaderLine::new(
                "OriginalStart",
                1,
                Type::String,
                "The position of the variant on the source contig prior to liftover.",
            )
            .map_err(unmapped)?,
        );
        h.addMetaDataLine(VCFInfoHeaderLine::new("OriginalAlleles",VCFHeaderLineCount::R,Type::String,"A list of the original alleles (including REF) of the variant prior to liftover.  If the alleles were not changed during liftover, this attribute will be omitted.").map_err(unmapped)?);
    }
    h.addMetaDataLine(VCFInfoHeaderLine::new("SwappedAlleles",0,Type::Flag,concat!(
        "The REF and the ALT alleles have been swapped in liftover due to changes in the reference. ",
        "It is possible that not all INFO annotations reflect this swap, and in the genotypes, ",
        "only the GT, PL, and AD fields have been modified. You should check the TAGS_TO_REVERSE parameter that was used ",
        "during the LiftOver to be sure.")).map_err(unmapped)?);
    h.addMetaDataLine(VCFInfoHeaderLine::new("ReverseComplementedAlleles",0,Type::Flag,"The REF and the ALT alleles have been reverse complemented in liftover since the mapping from the previous reference to the current one was on the negative strand.").map_err(unmapped)?);
    h.addMetaDataLine(VCFHeaderLine::new("reference", uri.to_string_lossy()).map_err(unmapped)?);
    Ok(h)
}
fn rejected(mut h: VCFHeader) -> Result<VCFHeader, Fault> {
    for (id, desc) in [
        (
            "CannotLiftOver",
            "Liftover of a variant that needed reverse-complementing failed for unknown reasons.",
        ),
        (
            "NoTarget",
            "Variant could not be lifted between genome builds.",
        ),
        (
            "MismatchedRefAllele",
            "Reference allele does not match reference genome sequence after liftover.",
        ),
        (
            "IndelStraddlesMultipleIntervals",
            "Reference allele in Indel is straddling multiple intervals in the chain, and so the results are not well defined.",
        ),
    ] {
        h.addMetaDataLine(VCFFilterHeaderLine::new(id, desc).map_err(unmapped)?);
    }
    h.addMetaDataLine(VCFInfoHeaderLine::new("AttemptedLocus",1,Type::String,"The locus of the variant in the TARGET prior to failing due to reference allele mismatching to the target reference.").map_err(unmapped)?);
    h.addMetaDataLine(VCFInfoHeaderLine::new("AttemptedAlleles",1,Type::String,"The alleles of the variant in the TARGET prior to failing due to reference allele mismatching to the target reference.").map_err(unmapped)?);
    Ok(h)
}

#[derive(Default)]
struct Stats {
    total: i64,
    failed: i64,
    mismatch: i64,
    swapped: i64,
    source: BTreeMap<JavaString, (i64, i64)>,
    dest: BTreeMap<JavaString, i64>,
}
impl Stats {
    fn report<T: Transport>(&self, ch: &mut Channel<T>) -> Result<(), Fault> {
        let mut ratios = vec![(self.failed + self.mismatch, self.total)];
        ratios.extend(self.source.values().copied());
        let limits = caps(ch)?;
        let percentages = functions::percent_ratios(ch, &limits, &ratios)?;
        let pct = &percentages[0];
        log(
            ch,
            Level::Info,
            &format!("Processed {} variants.", self.total),
        )?;
        log(
            ch,
            Level::Info,
            &format!("{} variants failed to liftover.", self.failed),
        )?;
        log(
            ch,
            Level::Info,
            &format!(
                "{} variants lifted over but had mismatching reference alleles after lift over.",
                self.mismatch
            ),
        )?;
        log(
            ch,
            Level::Info,
            &format!(
                "{pct} of variants were not successfully lifted over and written to the output."
            ),
        )?;
        log(ch, Level::Info, "liftover success by source contig:")?;
        for ((name, &(ok, total)), pct) in self.source.iter().zip(&percentages[1..]) {
            log(ch, Level::Info, &format!("{name}: {ok} / {total} ({pct})"))?;
        }
        log(ch, Level::Info, "lifted variants by target contig:")?;
        for (name, n) in &self.dest {
            log(ch, Level::Info, &format!("{name}: {n}"))?;
        }
        if self.dest.is_empty() {
            log(ch, Level::Info, "no successfully lifted variants")?;
        }
        log(
            ch,
            Level::Warning,
            &format!(
                "{} variants with a swapped REF/ALT were identified, but were not recovered.  See RECOVER_SWAPPED_REF_ALT and associated caveats.",
                self.swapped
            ),
        )
    }
}

struct Mapper {
    chain: LiftOver,
    references: BTreeMap<String, Vec<u8>>,
    min_match: f64,
    position: bool,
    original: bool,
    warn: bool,
    stats: Stats,
}
enum Outcome {
    Accepted(VariantContext),
    Rejected(VariantContext, bool),
    Missing(VariantContext, String),
}

impl Mapper {
    fn map<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        v: &VariantContext,
    ) -> Result<Outcome, Fault> {
        self.stats.total += 1;
        let entry = self
            .stats
            .source
            .entry(JavaString::of(v.getContig()))
            .or_default();
        entry.1 += 1;
        let reject = |reason: &str| {
            VariantContextBuilder::fromVariant(v)
                .filter(reason)
                .map_err(unmapped)?
                .make()
                .map_err(unmapped)
        };
        let source = Interval::new(v.getContig(), v.getStart(), v.getEnd());
        let target = self
            .chain
            .liftOverWithMinMatch(&source, self.min_match)
            .map_err(|e| exception(ch, e.className(), Some(e.getMessage().into())))?;
        let Some(t) = target else {
            self.stats.failed += 1;
            return Ok(Outcome::Rejected(reject("NoTarget")?, false));
        };
        if v.getReference().length() != t.length() {
            self.stats.failed += 1;
            return Ok(Outcome::Rejected(
                reject("IndelStraddlesMultipleIntervals")?,
                false,
            ));
        }
        let name = t.getContig().unwrap_or_default();
        let Some(seq) = self.references.get(name) else {
            self.stats.failed += 1;
            return Ok(Outcome::Missing(
                reject("NoTarget")?,
                format!("Encountered a contig, {name} that is not part of the target reference."),
            ));
        };
        let Some(x) = lift(v, &t, seq, self.position, self.original)? else {
            self.stats.failed += 1;
            return Ok(Outcome::Rejected(reject("CannotLiftOver")?, true));
        };
        let bases = target_bases(seq, x.getStart(), x.getEnd())?;
        if bases.eq_ignore_ascii_case(x.getReference().getBases()) {
            entry.0 += 1;
            *self.stats.dest.entry(JavaString::of(name)).or_default() += 1;
            return Ok(Outcome::Accepted(x));
        }
        if x.isBiallelic()
            && x.isSNP()
            && bases.eq_ignore_ascii_case(x.getAlternateAlleles()[0].getBases())
        {
            self.stats.swapped += 1;
        }
        self.stats.mismatch += 1;
        let locus = format!("{}:{}-{}", name, x.getStart(), x.getEnd());
        let alts = x
            .getAlternateAlleles()
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(",");
        let alleles = format!("{}->{alts}", x.getReference());
        let r = VariantContextBuilder::fromVariant(v)
            .filter("MismatchedRefAllele")
            .map_err(unmapped)?
            .attribute("AttemptedLocus", locus)
            .attribute("AttemptedAlleles", alleles)
            .make()
            .map_err(unmapped)?;
        Ok(Outcome::Rejected(r, true))
    }
}

impl<T: Transport> Program<T> for LiftoverVcf {
    fn reference_hts_path(&mut self, clp: &mut Clp<'_, T>) -> Result<Option<PicardHtsPath>, Fault> {
        clp.file_reference_hts_path("picard.vcf.LiftoverVcf$1", "REFERENCE_SEQUENCE")
    }
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = file(clp, CLASS, "INPUT")?;
        let chain_path = file(clp, CLASS, "CHAIN")?;
        let output_path = file(clp, CLASS, "OUTPUT")?;
        let reject_path = file(clp, CLASS, "REJECT")?;
        let reference = clp
            .reference_sequence
            .clone()
            .ok_or_else(|| Fault::Internal("missing reference".into()))?;
        bytes::assert_file_is_writable(clp.ch, &output_path)?;
        bytes::assert_file_is_writable(clp.ch, &reject_path)?;
        if common(clp)?.create_index {
            log(
                clp.ch,
                Level::Error,
                "CREATE_INDEX=true and DISABLE_SORT=true are mutually exclusive.",
            )?;
            return Ok(1);
        }
        let (Value::Double(min), Value::Bool(position), Value::Bool(original), Value::Bool(warn)) = (
            field(clp, CLASS, "LIFTOVER_MIN_MATCH")?,
            field(clp, CLASS, "WRITE_ORIGINAL_POSITION")?,
            field(clp, CLASS, "WRITE_ORIGINAL_ALLELES")?,
            field(clp, CLASS, "WARN_ON_MISSING_CONTIG")?,
        ) else {
            return Err(Fault::Internal("invalid liftover arguments".into()));
        };
        let ch = &mut *clp.ch;
        let mut chain = LiftOver::new(chain_path.to_string_lossy())
            .map_err(|e| exception(ch, e.className(), Some(e.getMessage().into())))?;
        chain.setShouldLogFailedIntervalsBelowThreshold(false);
        let mut reader = VCFFileReader::withRequirement(input.to_string_lossy(), false)
            .map_err(|e| read_error(ch, &input, e))?;
        log(ch, Level::Info, "Loading up the target reference genome.")?;
        let mut walker = ReferenceSequenceFileWalker::fromFile(reference.to_string_lossy())
            .map_err(|e| exception(ch, e.getClassName(), e.getMessage().map(str::to_owned)))?;
        let Some(dict) = walker.getSequenceDictionary().cloned() else {
            let path = runtime::file_absolute_path(ch, &reference)?;
            log(
                ch,
                Level::Error,
                &format!(
                    "Reference {path} must have an associated Dictionary .dict file in the same directory."
                ),
            )?;
            return Ok(1);
        };
        let mut references = BTreeMap::new();
        for rec in dict.getSequences() {
            let seq = walker
                .get(rec.getSequenceIndex())
                .map_err(|e| exception(ch, e.getClassName(), e.getMessage().map(str::to_owned)))?;
            references.insert(
                rec.getSequenceName().unwrap_or_default().to_owned(),
                seq.getBases().to_vec(),
            );
        }
        walker.close().map_err(unmapped)?;
        let mut mapper = Mapper {
            chain,
            references,
            min_match: f64::from_bits(min),
            position,
            original,
            warn,
            stats: Stats::default(),
        };
        let header = reader.getFileHeader().clone();
        let uri = runtime::file_to_uri(ch, &reference)?;
        let accepted_header = accepted(&header, &dict, position, &uri)?;
        let mut good = output(ch, &output_path)?;
        let result = (|| {
            hts_vcf::write_header(&mut good, &accepted_header)?;
            let mut bad = output(ch, &reject_path)?;
            let result = (|| {
                let rejected_header = rejected(header)?;
                hts_vcf::write_header(&mut bad, &rejected_header)?;
                log(
                    ch,
                    Level::Info,
                    "Lifting variants over and writing the output file. Variants will not be sorted.",
                )?;
                let mut progress = Progress::new(ch, CLASS, 1_000_000, "read")?;
                let mut rows = reader.iterator().map_err(|e| read_error(ch, &input, e))?;
                // Batch consecutive writes to the same stream. Stop at every
                // change of destination, message or progress boundary.
                let mut pending = Vec::new();
                let mut accepting = false;
                let mut emit = |ch: &mut Channel<T>, ok: bool, buf: &mut Vec<_>| {
                    let (header, out) = if ok {
                        (&accepted_header, &mut good)
                    } else {
                        (&rejected_header, &mut bad)
                    };
                    hts_vcf::records(ch, &input, &mut buf.drain(..), header, out, None, Ok)
                };
                for row in &mut rows {
                    let v = row.map_err(|e| read_error(ch, &input, e))?;
                    let (record, ok, count, message) = match mapper.map(ch, &v)? {
                        Outcome::Accepted(x) => (x, true, true, None),
                        Outcome::Rejected(x, count) => (x, false, count, None),
                        Outcome::Missing(x, msg) => (x, false, true, Some(msg)),
                    };
                    if !pending.is_empty() && accepting != ok {
                        emit(ch, accepting, &mut pending)?;
                    }
                    accepting = ok;
                    pending.push(Ok(record));
                    if pending.len() == 512
                        || message.is_some()
                        || (count && progress.remaining() == 1)
                    {
                        emit(ch, accepting, &mut pending)?;
                    }
                    if let Some(msg) = message {
                        log(
                            ch,
                            if mapper.warn {
                                Level::Warning
                            } else {
                                Level::Error
                            },
                            &msg,
                        )?;
                        if !mapper.warn {
                            return Ok(1);
                        }
                    }
                    if count {
                        progress.advance(ch, 1, v.getContig(), v.getStart())?;
                    }
                }
                if !pending.is_empty() {
                    emit(ch, accepting, &mut pending)?;
                }
                mapper.stats.report(ch)?;
                Ok::<i32, Fault>(0)
            })();
            finish(ch, bad, result)
        })();
        let result = result.and_then(|code| {
            if code == 0 {
                reader.close().map_err(|e| read_error(ch, &input, e))?;
            }
            Ok(code)
        });
        finish(ch, good, result)
    }
}

// Early returns in this command skip close, leaving the tail unflushed.
// Output::finish discards its buffer on the error path only.
fn finish<T: Transport>(
    ch: &mut Channel<T>,
    out: hts_vcf::Output<'_>,
    result: Result<i32, Fault>,
) -> Result<i32, Fault> {
    match result {
        Ok(0) => out.finish(ch, Ok(())).map(|()| 0),
        Ok(code) => {
            let _ = out.finish(ch, Err(Fault::Internal("discard unclosed VCF tail".into())));
            Ok(code)
        }
        Err(e) => out.finish(ch, Err(e)).map(|()| 0),
    }
}
