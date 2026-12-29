//! Port of picard.arrays.MergePedIntoVcf.
#![allow(non_snake_case)]

use super::z_call_ped_file::{ZCallPedFile, at, split};
use crate::picard::{
    cmdline::command_line_program::NativeResult, vcf::vcf_utils::open_variant_reader,
};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMSequenceDictionary,
        util::{IOUtil, Log, ProgressLogger},
    },
    variant::{
        variantcontext::{
            Allele, GenotypeBuilder, VariantAttribute, VariantAttributes, VariantContext,
            VariantContextBuilder,
            writer::{VCFRecordBatch, VariantContextWriter, VariantContextWriterBuilder},
        },
        vcf::{
            VCFCodec, VCFConstants, VCFFormatHeaderLine, VCFHeader, VCFHeaderLine,
            VCFHeaderLineType, VCFHeaderVersion, VCFInfoHeaderLine, VCFReader,
        },
    },
};
use std::{
    collections::HashMap,
    fs,
    io::{self, BufRead, BufReader, Read},
    path::Path,
    sync::{Arc, LazyLock, Mutex, PoisonError, mpsc::sync_channel},
    thread,
};

const CLASS: &str = "picard.arrays.MergePedIntoVcf";
type Thresholds = HashMap<String, [String; 2]>;
// Picard retains all previously parsed entries in a static map, even if a
// later line of the same input causes the invocation to fail.
static THRESHOLDS: LazyLock<Mutex<Thresholds>> = LazyLock::new(|| Mutex::new(HashMap::new()));

pub struct MergePedIntoVcf;

impl MergePedIntoVcf {
    pub fn doWork(
        original_vcf: &str,
        ped_file: &str,
        map_file: &str,
        thresholds_file: &str,
        zcall_version: &str,
        output: &str,
    ) -> NativeResult<i32> {
        for path in [ped_file, map_file, thresholds_file] {
            IOUtil::assertFileIsReadable(path).map_err(|e| format!("{}: {e}", e.className()))?;
        }
        IOUtil::assertFileIsWritable(output).map_err(|e| format!("{}: {e}", e.className()))?;

        let result = (|| -> NativeResult<()> {
            let mut thresholds = THRESHOLDS.lock().unwrap_or_else(PoisonError::into_inner);
            Self::parseZCallThresholds(Path::new(thresholds_file), &mut thresholds)?;
            let calls = ZCallPedFile::fromFile(ped_file, map_file)?;
            let mut reader = open_variant_reader(Path::new(original_vcf), false)?;
            let mut header = reader.getFileHeader().clone();
            if header.getGenotypeSamples().len() > 1 {
                return Err(
                    "picard.PicardException: MergePedIntoVCF only works with single-sample VCFs."
                        .into(),
                );
            }
            let plan = ParallelInput::open(original_vcf, output, &header);
            Self::addAdditionalHeaderFields(
                &mut header,
                zcall_version,
                Path::new(thresholds_file),
            )?;
            let records = reader.iterator()?;
            let dictionary = header.getSequenceDictionary()?;
            Self::writeVcf(
                records,
                output,
                dictionary,
                &header,
                &calls,
                &thresholds,
                plan,
            )
        })();
        // Only the preflight is outside the original try/catch. The catch
        // prints the throwable and its causes, then execution returns zero.
        if let Err(error) = result {
            eprintln!("{error}");
            let mut source = error.source();
            while let Some(cause) = source {
                eprintln!("Caused by: {cause}");
                source = cause.source();
            }
        }
        Ok(0)
    }

    fn parseZCallThresholds(path: &Path, thresholds: &mut Thresholds) -> NativeResult<()> {
        // Files.lines reads UTF-8 strictly, with CR, LF and CRLF line breaks.
        let data = fs::read(path).map_err(|e| {
            format!("picard.PicardException: Error parsing ZCall Thresholds File\nCaused by: {e}")
        })?;
        let mut rest = data.as_slice();
        while !rest.is_empty() {
            let end = rest
                .iter()
                .position(|b| matches!(b, b'\r' | b'\n'))
                .unwrap_or(rest.len());
            let (line, ending) = rest.split_at(end);
            rest = if ending.starts_with(b"\r\n") {
                &ending[2..]
            } else {
                ending.get(1..).unwrap_or_default()
            };
            let text=std::str::from_utf8(line).map_err(|e|{
                let malformed=&line[e.valid_up_to()..];
                let n=match malformed {
                    [0xed,0xa0..=0xbf,0x80..=0xbf,..]=>3,
                    _=>e.error_len().unwrap_or(malformed.len()),
                };
                format!("java.io.UncheckedIOException: java.nio.charset.MalformedInputException: Input length = {n}")
            })?;
            let fields = split(text, true);
            let x = at(&fields, 1)?;
            let y = at(&fields, 2)?;
            let pair=match (x=="NA",y=="NA") {
                (true,true)=>[".".to_owned(),".".to_owned()],
                (false,false)=>[x.to_owned(),y.to_owned()],
                _=>return Err("picard.PicardException: Thresholds should either both exist or both not exist.".into()),
            };
            thresholds.insert(fields[0].to_owned(), pair);
        }
        Ok(())
    }

    fn addAdditionalHeaderFields(
        header: &mut VCFHeader,
        version: &str,
        thresholds: &Path,
    ) -> NativeResult<()> {
        let filename = thresholds
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or_default();
        header.addMetaDataLine(VCFHeaderLine::new("zcallVersion", version)?);
        header.addMetaDataLine(VCFHeaderLine::new("zcallThresholds", filename)?);
        for (key, description) in [
            ("zthresh_X", "zCall X threshold"),
            ("zthresh_Y", "zCall Y threshold"),
        ] {
            header.addMetaDataLine(VCFInfoHeaderLine::new(
                key,
                1,
                VCFHeaderLineType::Float,
                description,
            )?);
        }
        for (key, description) in [
            ("GTA", "Illumina Autocall Genotype"),
            ("GTZ", "zCall Genotype"),
        ] {
            header.addMetaDataLine(VCFFormatHeaderLine::new(
                key,
                1,
                VCFHeaderLineType::String,
                description,
            )?);
        }
        Ok(())
    }

    fn writeVcf(
        mut variants: impl Iterator<Item = io::Result<VariantContext>>,
        output: &str,
        dictionary: Option<SAMSequenceDictionary>,
        header: &VCFHeader,
        calls: &ZCallPedFile,
        thresholds: &Thresholds,
        plan: Option<ParallelInput>,
    ) -> NativeResult<()> {
        let mut progress = ProgressLogger::withFrequency(Log::getInstance(CLASS), 10_000)?;
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setOutputFile(output)?
            .setReferenceDictionary(dictionary)
            .setOptions(VariantContextWriterBuilder::defaultOptions());
        let mut writer = builder.build()?;
        let result = (|| -> NativeResult<()> {
            writer.writeHeader(header)?;
            if let Some(input) = plan
                && let Some(batch) = writer.newVCFBatch()
            {
                match input.write(writer.as_mut(), batch, calls, thresholds, &mut progress)? {
                    Completion::All => return Ok(()),
                    Completion::Replay(count) => {
                        // The original iterator owns Java's lookahead and line
                        // numbers. Replay through the last committed row only
                        // on exceptional input, never re-emitting a record.
                        for row in variants.by_ref().take(count) {
                            row?;
                        }
                    }
                }
            }
            for record in variants {
                let context = Self::convertRecord(record?, calls, thresholds)?;
                progress.recordPosition(Some("0"), 0);
                writer.add(context)?;
            }
            Ok(())
        })();
        // Finalize the header, preceding rows and any index even on failure.
        // A close failure is secondary to a pending conversion error.
        let closed = writer.close();
        result?;
        closed?;
        Ok(())
    }

    fn convertRecord(
        context: VariantContext,
        calls: &ZCallPedFile,
        thresholds: &Thresholds,
    ) -> NativeResult<VariantContext> {
        let id = context.getID();
        let limits = thresholds.get(id);
        let original=context.getGenotypeByIndex(0)?
                    .ok_or("java.lang.NullPointerException: Cannot invoke \"htsjdk.variant.variantcontext.Genotype.getExtendedAttributes()\" because \"originalGenotype\" is null")?;
        let mut attributes = original.getExtendedAttributes();
        // Match VCFEncoder::buildAlleleStrings, including the no-call
        // entry and last-index wins, without retaining mutable keys.
        fn key(a: &Allele) -> (bool, &[u8]) {
            (a.isReference(), a.getDisplayBases())
        }
        let no_call = Allele::NO_CALL;
        let mut codes = HashMap::with_capacity(context.getAlleles().len() + 1);
        codes.insert(key(&no_call), VCFConstants::EMPTY_ALLELE.to_owned());
        for (i, allele) in context.getAlleles().iter().enumerate() {
            codes.insert(key(allele), i.to_string());
        }
        let pair = calls.getAlleles(id).ok_or_else(|| {
            format!("picard.PicardException: No zCall alleles found for snp {id}")
        })?;
        let alleles = Self::buildNewAllelesFromZCall(pair, context.getAttributes())?;
        fn encode<'m>(codes: &'m HashMap<(bool, &[u8]), String>, a: &'m Allele) -> &'m str {
            codes.get(&key(a)).map_or("null", String::as_str)
        }
        let old = |index| {
            original
                .getAllele(index)
                .map_err(|e| format!("{}: {e}", e.className()))
        };
        let autocall = format!("{}/{}", encode(&codes, old(0)?), encode(&codes, old(1)?));
        // The Java decoder uses GenotypeBuilder.NO_ATTRIBUTES for
        // genotypes without extended fields. Its unmodifiable map
        // rejects the first put after both old alleles were evaluated.
        if attributes.is_empty() {
            return Err("java.lang.UnsupportedOperationException".into());
        }
        attributes.insert("GTA".to_owned(), autocall.into());
        let zcall = format!(
            "{}/{}",
            encode(&codes, &alleles[0]),
            encode(&codes, &alleles[1])
        );
        attributes.insert("GTZ".to_owned(), zcall.into());
        let sample = original
            .getSampleName()
            .ok_or("java.lang.NullPointerException")?;
        // The constructor intentionally drops phase and primary
        // fields such as AD, DP, GQ and PL from the old genotype.
        let gt = GenotypeBuilder::createWithAttributes(sample, alleles, &attributes);
        // The input record is never observed again. Move the INFO values
        // and their ordering into the builder once the old calls are read.
        let mut builder = VariantContextBuilder::fromOwnedVariant(context);
        if let Some([x, y]) = limits {
            builder
                .attribute("zthresh_X", x.clone())
                .attribute("zthresh_Y", y.clone());
        }
        builder.genotypeList([gt]);
        // Preserve both validation passes while carrying the same map
        // through chromosome counting and the final record.
        Ok(builder.makeOwnedWithChromosomeCounts(false)?)
    }

    fn buildNewAllelesFromZCall(
        pair: &str,
        attributes: &VariantAttributes,
    ) -> NativeResult<Vec<Allele>> {
        // The PED reader has already required one UTF-16 code unit per field.
        let mut codes = pair.chars();
        let first = codes
            .next()
            .ok_or("java.lang.StringIndexOutOfBoundsException: String index out of range: 0")?;
        let second = codes
            .next()
            .ok_or("java.lang.StringIndexOutOfBoundsException: String index out of range: 1")?;
        let text = |key: &str| match attributes.get(key) {
            None | Some(VariantAttribute::Null) => "null".to_owned(),
            Some(value) => value.to_string(),
        };
        let a = text("ALLELE_A");
        let b = text("ALLELE_B");
        Ok(vec![
            Self::translateAllele(&a, &b, first)?,
            Self::translateAllele(&a, &b, second)?,
        ])
    }

    fn translateAllele(a: &str, b: &str, code: char) -> NativeResult<Allele> {
        match code {
            'A' => Self::formatAllele(a),
            'B' => Self::formatAllele(b),
            '0' => Ok(Allele::NO_CALL),
            _ => Err(format!("picard.PicardException: Illegal allele: {code}").into()),
        }
    }

    fn formatAllele(text: &str) -> NativeResult<Allele> {
        let result = if text == Allele::SPAN_DEL_STRING {
            return Ok(Allele::SPAN_DEL);
        } else if text.contains('*') {
            let replaced = text.replace('*', " ");
            Allele::create(replaced.trim_matches(|c: char| c <= ' '), true)
        } else {
            Allele::create(text, false)
        };
        Ok(result.map_err(|e| format!("{}: {e}", e.className()))?)
    }
}

enum Completion {
    All,
    Replay(usize),
}

/// Only local, uncompressed VCFs can be re-read after a speculative
/// conversion error. Leave pipes, binary inputs and other versions on
/// their existing cursor and do not start workers for short files.
struct ParallelInput {
    reader: BufReader<fs::File>,
    header: Arc<VCFHeader>,
    workers: usize,
}

impl ParallelInput {
    fn open(path: &str, output: &str, header: &VCFHeader) -> Option<Self> {
        let workers = thread::available_parallelism().ok()?.get().min(32);
        if workers < 2
            || !path.ends_with(".vcf")
            || header.getGenotypeSamples().len() != 1
            || header
                .getVCFHeaderVersion()
                .is_some_and(|v| v != VCFHeaderVersion::VCF4_2)
        {
            return None;
        }
        let meta = fs::metadata(path).ok()?;
        if !meta.is_file() || meta.len() < 4 * 1024 * 1024 {
            return None;
        }
        // Never open a second buffered reader for in-place conversion.
        // The scalar cursor determines any prefix after output truncation.
        if let Ok(target) = fs::metadata(output) {
            #[cfg(unix)]
            {
                use std::os::unix::fs::MetadataExt;
                if (target.dev(), target.ino()) == (meta.dev(), meta.ino()) {
                    return None;
                }
            }
            #[cfg(not(unix))]
            {
                let _ = target;
                return None;
            }
        }
        let mut reader = BufReader::with_capacity(256 * 1024, fs::File::open(path).ok()?);
        let mut line = String::new();
        reader.read_line(&mut line).ok()?;
        if line != "##fileformat=VCFv4.2\n" {
            return None;
        }
        loop {
            line.clear();
            if reader.read_line(&mut line).ok()? == 0 || !line.is_ascii() || line.contains('\r') {
                return None;
            }
            if line.starts_with("#CHROM\t") {
                break;
            }
            if !line.starts_with("##") || line.starts_with("##fileformat=") {
                return None;
            }
        }
        Some(Self {
            reader,
            header: Arc::new(header.clone()),
            workers,
        })
    }

    fn chunk(&mut self) -> Option<Vec<u8>> {
        let mut data = Vec::with_capacity(104 * 1024);
        let mut stream = self.reader.by_ref().take(1024 * 1024);
        for _ in 0..256 {
            if stream.read_until(b'\n', &mut data).ok()? == 0 || data.len() >= 96 * 1024 {
                break;
            }
        }
        (stream.limit() > 0).then_some(data)
    }

    fn convert(
        data: Vec<u8>,
        codec: &mut VCFCodec,
        mut batch: VCFRecordBatch,
        calls: &ZCallPedFile,
        thresholds: &Thresholds,
    ) -> Option<(usize, VCFRecordBatch)> {
        if !data.is_ascii() || data.contains(&b'\r') {
            return None;
        }
        let data = std::str::from_utf8(&data).ok()?;
        let mut count = 0;
        for line in data.split_terminator('\n') {
            let row = codec.decode(line).ok()??;
            let converted = MergePedIntoVcf::convertRecord(row, calls, thresholds).ok()?;
            batch.add(converted).ok()?;
            count += 1;
        }
        Some((count, batch))
    }

    fn write(
        mut self,
        writer: &mut dyn VariantContextWriter,
        template: VCFRecordBatch,
        calls: &ZCallPedFile,
        thresholds: &Thresholds,
        progress: &mut ProgressLogger,
    ) -> NativeResult<Completion> {
        let mut committed = 0;
        thread::scope(|scope| {
            let mut senders = Vec::new();
            let mut results = Vec::new();
            for _ in 0..self.workers {
                let mut codec = VCFCodec::new();
                codec.disableOnTheFlyModifications();
                codec.setVCFHeader(Arc::clone(&self.header), VCFHeaderVersion::VCF4_2)?;
                let (send, jobs) = sync_channel::<Option<Vec<u8>>>(1);
                let (result, receive) = sync_channel(1);
                let batch = template.clone();
                let worker = thread::Builder::new().spawn_scoped(scope, move || {
                    while let Ok(input) = jobs.recv() {
                        let output = input.and_then(|data| {
                            Self::convert(data, &mut codec, batch.clone(), calls, thresholds)
                        });
                        if result.send(output).is_err() {
                            break;
                        }
                    }
                });
                if worker.is_err() {
                    return Ok(Completion::Replay(0));
                }
                senders.push(send);
                results.push(receive);
            }
            // Bounded channels let the reader and encoder workers overlap
            // disk access with ordered output, with one queued job per lane.
            let reader = thread::Builder::new().spawn_scoped(scope, move || {
                for send in senders.iter().cycle() {
                    let next = self.chunk();
                    if next.as_ref().is_some_and(Vec::is_empty) {
                        break;
                    }
                    let failed = next.is_none();
                    if send.send(next).is_err() || failed {
                        break;
                    }
                }
            });
            if reader.is_err() {
                return Ok(Completion::Replay(0));
            }
            let mut previous = None;
            let mut next = 0;
            loop {
                // Read in dispatch order. The first disconnected lane
                // marks EOF, while None requests ordinary cursor replay.
                let ready = match results[next].recv() {
                    Ok(Some(block)) => Some(block),
                    Ok(None) => return Ok(Completion::Replay(committed)),
                    Err(_) => None,
                };
                next = (next + 1) % results.len();
                // The reference iterator reads the next record before it
                // returns the current one. Hold one block until the next is
                // known good so replay always starts before a possible error.
                if let Some((count, batch)) = previous.take() {
                    writer.addVCFBatch(&batch)?;
                    for _ in 0..count {
                        progress.recordPosition(Some("0"), 0);
                    }
                    committed += count;
                }
                if ready.is_none() {
                    return Ok(Completion::All);
                }
                previous = ready;
            }
        })
    }
}
