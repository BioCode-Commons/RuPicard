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
            VariantContextBuilder, VariantContextUtils, writer::VariantContextWriterBuilder,
        },
        vcf::{
            VCFConstants, VCFFormatHeaderLine, VCFHeader, VCFHeaderLine, VCFHeaderLineType,
            VCFInfoHeaderLine, VCFReader,
        },
    },
};
use std::{
    collections::HashMap,
    fs, io,
    path::Path,
    sync::{LazyLock, Mutex, PoisonError},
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
            Self::addAdditionalHeaderFields(
                &mut header,
                zcall_version,
                Path::new(thresholds_file),
            )?;
            let records = reader.iterator()?;
            let dictionary = header.getSequenceDictionary()?;
            Self::writeVcf(records, output, dictionary, &header, &calls, &thresholds)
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
        variants: impl Iterator<Item = io::Result<VariantContext>>,
        output: &str,
        dictionary: Option<SAMSequenceDictionary>,
        header: &VCFHeader,
        calls: &ZCallPedFile,
        thresholds: &Thresholds,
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
            for record in variants {
                let context = record?;
                let mut builder = VariantContextBuilder::fromVariant(&context);
                let id = context.getID();
                if let Some([x, y]) = thresholds.get(id) {
                    builder
                        .attribute("zthresh_X", x.clone())
                        .attribute("zthresh_Y", y.clone());
                }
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
                fn encode<'m>(
                    codes: &'m HashMap<(bool, &[u8]), String>,
                    a: &'m Allele,
                ) -> &'m str {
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
                let zcall = format!("{}/{}", encode(&codes, &alleles[0]), encode(&codes, &alleles[1]));
                attributes.insert("GTZ".to_owned(), zcall.into());
                let sample = original
                    .getSampleName()
                    .ok_or("java.lang.NullPointerException")?;
                // The constructor intentionally drops phase and primary
                // fields such as AD, DP, GQ and PL from the old genotype.
                let gt = GenotypeBuilder::createWithAttributes(sample, alleles, &attributes);
                builder.genotypeList([gt]);
                progress.recordPosition(Some("0"), 0);
                VariantContextUtils::calculateChromosomeCountsForBuilder(&mut builder, false)?;
                writer.add(
                    builder
                        .make()
                        .map_err(|e| format!("{}: {e}", e.className()))?,
                )?;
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
