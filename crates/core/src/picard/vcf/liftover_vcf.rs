//! Port of `picard/vcf/LiftoverVcf.java` (owner: T23).

use crate::helpers::hts_pipeline2::{Codec as SpillCodec, VcfSpill, spill};
use crate::{
    helpers::{
        hts_records::{common, exception, field},
        hts_vcf::{self, file, read_error, unmapped},
        hts_vcf2::{self, Progress, header_error, output},
        hts_wgs::caps,
    },
    picard::{
        cmdline::command_line_program::{Clp, Program},
        nio::picard_hts_path::PicardHtsPath,
        picard_exception::throwable,
        util::liftover_utils::{lift, target_bases},
    },
};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMSequenceDictionary,
        liftover::LiftOver,
        reference::ReferenceSequenceFileWalker,
        util::{Interval, Log, LogStream, SortingCollection, SortingCollectionCodec, SortingError},
    },
    tribble::{
        index::{DynamicIndexCreator, Index, IndexBalanceApproach, IndexCreator},
        util::LittleEndianOutputStream,
    },
    variant::{
        variantcontext::{
            VariantContext, VariantContextBuilder,
            writer::{VCFWriter, VariantContextWriter},
        },
        vcf::{
            VCFFileReader, VCFFilterHeaderLine, VCFHeader, VCFHeaderLine, VCFHeaderLineCount,
            VCFHeaderLineType as Type, VCFInfoHeaderLine, VCFReader, VCFRecordCodec,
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
use std::{
    cell::RefCell,
    collections::BTreeMap,
    fs::File,
    io::{self, BufWriter, Read, Write},
    sync::{Arc, mpsc},
};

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
    messages: Option<LiftLog>,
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
        let name = format!("{}:{}-{}", v.getContig(), v.getStart(), v.getEnd());
        let source = Interval::withStrandAndName(
            v.getContig(),
            v.getStart(),
            v.getEnd(),
            false,
            Some(&name),
        );
        let target = self
            .chain
            .liftOverWithMinMatch(&source, self.min_match)
            .map_err(|e| exception(ch, e.className(), Some(e.getMessage().into())))?;
        if let Some(log) = &self.messages {
            log.replay(ch, source.length(), self.min_match)?;
        }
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

// Use the same VCF 4.2 spill representation as SortVcf. QUAL has to be
// formatted before a spill as well as on the final write. Save the JVM text
// alongside each in-memory variant, and batch it again for decoded rows.
#[derive(Clone)]
struct Row {
    vc: VariantContext,
    qual: Option<String>,
}

fn prepare<T: Transport>(ch: &mut Channel<T>, rows: &mut [Row]) -> Result<(), Fault> {
    let needs = |r: &Row| r.qual.is_none() && r.vc.hasLog10PError();
    let args: Vec<_> = rows
        .iter()
        .filter(|r| needs(r))
        .map(|r| Value::Double(r.vc.getPhredScaledQual().to_bits()))
        .collect();
    if !args.is_empty() {
        let text = hts_vcf::qualities(ch, &args, &mut None)?;
        let mut fields = text.split_terminator('\t');
        for row in rows.iter_mut().filter(|r| needs(r)) {
            let q = fields
                .next()
                .ok_or_else(|| Fault::Internal("short QUAL batch".into()))?;
            row.qual = Some(q.strip_suffix(".00").unwrap_or(q).to_owned());
        }
    }
    Ok(())
}

#[derive(Clone)]
struct Codec {
    codec: VcfSpill,
    header: Arc<VCFHeader>,
    strict: bool,
}
#[derive(Debug)]
struct Missing(String);
impl std::fmt::Display for Missing {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for Missing {}

impl Codec {
    // HTSJDK VCFWriter.writeAndResetBuffer delivers one complete line to
    // the output stream. Keep the spill codec's individual writes private.
    fn write_record(&mut self, row: &Row, stream: &mut dyn Write) -> io::Result<()> {
        let mut line = Vec::new();
        self.encode(row, &mut line)?;
        // The sorter keeps UTF-8. Convert only on final output.
        let text = std::str::from_utf8(&line).map_err(io::Error::other)?;
        stream.write_all(&hts_vcf::vcf_bytes(text))
    }
}

impl SortingCollectionCodec<Row> for Codec {
    fn encode(&mut self, row: &Row, stream: &mut dyn Write) -> io::Result<()> {
        if self.strict
            && let Some(msg) = hts_vcf2::missing(&row.vc, &self.header)
                .map_err(|e| io::Error::other(format!("{e:?}")))?
        {
            return Err(io::Error::other(Missing(msg.to_string_lossy())));
        }
        let Some(q) = &row.qual else {
            return self.codec.encode(&row.vc, stream);
        };
        let mut buf = Vec::new();
        self.codec.encode(&row.vc, &mut buf)?;
        let mut tabs = buf
            .iter()
            .enumerate()
            .filter_map(|(i, b)| (*b == b'\t').then_some(i));
        let (Some(a), Some(b)) = (tabs.nth(4), tabs.next()) else {
            return Err(io::Error::other("missing QUAL"));
        };
        stream.write_all(&buf[..=a])?;
        stream.write_all(q.as_bytes())?;
        stream.write_all(&buf[b..])
    }
    fn decode(&mut self, stream: &mut dyn Read) -> io::Result<Option<Row>> {
        Ok(self.codec.decode(stream)?.map(|vc| Row { vc, qual: None }))
    }
}
fn encode_error<T: Transport>(ch: &mut Channel<T>, err: io::Error) -> Fault {
    if let Some(missing) = err.get_ref().and_then(|e| e.downcast_ref::<Missing>()) {
        return exception(
            ch,
            "java.lang.IllegalStateException",
            Some(missing.0.clone()),
        );
    }
    unmapped(err)
}
fn sort_error<T: Transport>(ch: &mut Channel<T>, err: SortingError) -> Fault {
    if let Some(f) = spill(ch, &err, SpillCodec::Vcf) {
        return f;
    }
    match err {
        SortingError::RuntimeIOException(io) => encode_error(ch, io),
        e => unmapped(e),
    }
}

fn create<T: Transport>(ch: &mut Channel<T>, path: &str, msg: String) -> Result<File, Fault> {
    File::create(path).map_err(|e| {
        match bytes::write_text(ch, bytes::Write::BufferedWriter, &JavaString::of(path), &[]) {
            Err(Fault::Thrown(cause)) => throwable(
                ch,
                "htsjdk.samtools.util.RuntimeIOException",
                Some(&JavaString::of(&msg)),
                Some(&cause),
            ),
            Err(f) => f,
            Ok(()) => unmapped(e),
        }
    })
}

// A failed interval is reported by the library at the point of intersection.
// Keep the chain ID and intersection length and send the numeric parts to the
// JVM, so Log uses its own Float and Double text, level and timestamp.
struct Sink(mpsc::Sender<Vec<u8>>);
impl Write for Sink {
    fn write(&mut self, b: &[u8]) -> io::Result<usize> {
        self.0
            .send(b.to_vec())
            .map_err(|_| io::ErrorKind::BrokenPipe)?;
        Ok(b.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}
struct LiftLog {
    old: LogStream,
    queue: mpsc::Receiver<Vec<u8>>,
}
impl LiftLog {
    fn new() -> Self {
        let old = Log::getGlobalPrintStream();
        let (tx, queue) = mpsc::channel();
        Log::setGlobalPrintStream(LogStream::new(Sink(tx)));
        Self { old, queue }
    }
    fn replay<T: Transport>(&self, ch: &mut Channel<T>, size: i32, min: f64) -> Result<(), Fault> {
        for bytes in self.queue.try_iter() {
            let line = String::from_utf8_lossy(&bytes);
            let (prefix, n) = line
                .split_once("\tLiftOver\t")
                .and_then(|(_, s)| s.rsplit_once(" < minMatchSize "))
                .and_then(|(s, _)| Some((s, s.rsplit_once(' ')?.1.parse::<i32>().ok()?)))
                .ok_or_else(|| Fault::Internal(format!("unexpected LiftOver log: {line}")))?;
            runtime::log(
                ch,
                "htsjdk.samtools.liftover.LiftOver",
                Level::Info,
                None,
                &[
                    Value::str(prefix),
                    Value::str(" < minMatchSize "),
                    Value::Double((min * f64::from(size)).to_bits()),
                    Value::str(" ("),
                    Value::Float((n as f32 / size as f32).to_bits()),
                    Value::str(" < "),
                    Value::Double(min.to_bits()),
                    Value::str(")"),
                ],
            )?;
            ch.flush()?;
        }
        Ok(())
    }
}
impl Drop for LiftLog {
    fn drop(&mut self) {
        Log::setGlobalPrintStream(self.old.clone());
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
        let opts = common(clp)?;
        let (Value::Bool(unsorted), Value::Bool(allow), Value::Bool(report)) = (
            field(clp, CLASS, "DISABLE_SORT")?,
            field(clp, CLASS, "ALLOW_MISSING_FIELDS_IN_HEADER")?,
            field(clp, CLASS, "LOG_FAILED_INTERVALS")?,
        ) else {
            return Err(Fault::Internal("invalid liftover options".into()));
        };
        if opts.create_index && unsorted {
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
        chain.setShouldLogFailedIntervalsBelowThreshold(report);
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
            messages: report.then(LiftLog::new),
            references,
            min_match: f64::from_bits(min),
            position,
            original,
            warn,
            stats: Stats::default(),
        };
        let header = reader.getFileHeader().clone();
        let uri = runtime::file_to_uri(ch, &reference)?;
        let accepted_header = Arc::new(accepted(&header, &dict, position, &uri)?);
        let path = output_path.to_string_lossy();
        let file = create(ch, &path, format!("File not found: {path}"))?;
        let mut buf = BufWriter::with_capacity(128 * 1024, file);
        let mut index = (!unsorted)
            .then(|| DynamicIndexCreator::new(&path, IndexBalanceApproach::FOR_SEEK_TIME));
        let mut end = 0;
        let result: Result<i32, Fault> = (|| {
            let mut good = VCFWriter::new(None, &mut buf, None, false, false, true, false)
                .map_err(unmapped)?;
            good.writeHeader(&accepted_header).map_err(unmapped)?;
            let mut bad = output(ch, &reject_path)?;
            let failed = RefCell::new(None);
            let check = |ch: &mut Channel<T>| match failed.take() {
                None => Ok(()),
                Some(e) => Err(header_error(ch, e)),
            };
            let mut sorter = None;
            let mut codec = Codec {
                codec: VcfSpill::new(
                    VCFRecordCodec::withMissingFields(accepted_header.clone(), true)
                        .map_err(unmapped)?,
                ),
                header: accepted_header.clone(),
                strict: !allow,
            };
            let result = (|| {
                let rejected_header = rejected(header)?;
                hts_vcf::write_header(&mut bad, &rejected_header)?;
                if unsorted {
                    log(
                        ch,
                        Level::Info,
                        "Lifting variants over and writing the output file. Variants will not be sorted.",
                    )?;
                } else {
                    log(
                        ch,
                        Level::Info,
                        "Lifting variants over and sorting (not yet writing the output file.)",
                    )?;
                    let order = accepted_header
                        .getVCFRecordComparator()
                        .map_err(|e| header_error(ch, e))?;
                    let errors = &failed;
                    let compare = move |a: &Row, b: &Row| {
                        order.compare(&a.vc, &b.vc).unwrap_or_else(|e| {
                            errors.replace(Some(e));
                            0
                        })
                    };
                    let dirs = clp.tmp_dir.iter().map(JavaString::to_string_lossy);
                    let mut spill = codec.clone();
                    spill.strict &= opts.validation_stringency == "STRICT";
                    let limit = opts
                        .max_records_in_ram
                        .ok_or_else(|| Fault::Internal("missing MAX_RECORDS_IN_RAM".into()))?;
                    sorter = Some(
                        SortingCollection::newInstanceFromPaths(spill, compare, limit, dirs)
                            .map_err(unmapped)?,
                    );
                }
                let mut progress = Progress::new(ch, CLASS, 1_000_000, "read")?;
                let mut rows = reader.iterator().map_err(|e| read_error(ch, &input, e))?;
                // Batch consecutive writes to the same stream. Stop at every
                // change of destination, message or progress boundary.
                let mut pending = Vec::new();
                let mut accepting = false;
                let mut emit = |ch: &mut Channel<T>,
                                ok: bool,
                                pending: &mut Vec<VariantContext>| {
                    if !ok {
                        let it = &mut pending.drain(..).map(Ok);
                        return if allow {
                            hts_vcf::records(ch, &input, it, &rejected_header, &mut bad, None, Ok)
                        } else {
                            hts_vcf2::records(ch, &input, it, &rejected_header, &mut bad, None)
                        };
                    }
                    let mut batch = pending
                        .drain(..)
                        .map(|vc| Row { vc, qual: None })
                        .collect::<Vec<_>>();
                    prepare(ch, &mut batch)?;
                    for r in batch {
                        if let Some(s) = sorter.as_mut() {
                            let result = s.add(r);
                            check(ch)?;
                            result.map_err(|e| sort_error(ch, e))?;
                        } else {
                            codec
                                .write_record(&r, good.getOutputStream())
                                .map_err(|e| encode_error(ch, e))?;
                        }
                    }
                    Ok(())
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
                    pending.push(record);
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
            let code = finish(ch, bad, result)?;
            if code != 0 {
                return Ok(code);
            }
            reader.close().map_err(|e| read_error(ch, &input, e))?;
            if let (Some(sorter), Some(index)) = (&mut sorter, &mut index) {
                sorter.doneAdding().map_err(|e| sort_error(ch, e))?;
                let mut written = Progress::new(ch, CLASS, 1_000_000, "written")?;
                log(ch, Level::Info, "Writing out sorted records to final VCF.")?;
                {
                    let it = sorter.iterator();
                    check(ch)?;
                    let mut it = it.map_err(|e| sort_error(ch, e))?;
                    loop {
                        let mut batch = Vec::new();
                        for row in it.by_ref().take(written.remaining().min(512)) {
                            check(ch)?;
                            batch.push(row.map_err(|e| sort_error(ch, e))?);
                        }
                        if batch.is_empty() {
                            break;
                        }
                        prepare(ch, &mut batch)?;
                        for r in batch {
                            index
                                .addFeature(&r.vc, good.getPosition())
                                .map_err(unmapped)?;
                            codec
                                .write_record(&r, good.getOutputStream())
                                .map_err(|e| encode_error(ch, e))?;
                            written.advance(ch, 1, r.vc.getContig(), r.vc.getStart())?;
                        }
                    }
                }
                sorter.cleanup();
            }
            end = good.getPosition();
            good.close().map_err(unmapped)?;
            Ok(0)
        })();
        // On an early return Picard does not close the accepted writer.
        drop(buf.into_parts());
        let code = result?;
        if code == 0
            && let Some(mut index) = index
        {
            index.setIndexSequenceDictionary(&dict);
            let idx = index.finalizeIndex(end).map_err(unmapped)?;
            // Tribble.indexPath uses an absolute path, whereas the writer
            // names the VCF in its close exception by its absolute URI.
            let absolute = runtime::file_absolute_path(ch, &output_path)?;
            let uri = runtime::hts_path_uri_string(ch, &absolute)?
                .ok_or_else(|| Fault::Internal("missing output URI".into()))?;
            let mut f = create(
                ch,
                &format!("{absolute}.idx"),
                format!("Unable to close index for {uri}"),
            )?;
            idx.write(&mut LittleEndianOutputStream::new(&mut f))
                .map_err(unmapped)?;
        }
        Ok(code)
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
