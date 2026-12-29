//! Port of picard.arrays.VcfToAdpc.
#![allow(non_snake_case)]

use super::illumina::{
    illumina_adpc_file_writer::{IlluminaAdpcFileWriter, Record},
    illumina_genotype::IlluminaGenotype,
};
use crate::helpers::paths::absolute_path;
use crate::helpers::{exceptions, hts_fingerprint::path_uri, lifecycle};
use crate::picard::{
    cmdline::command_line_program::{NativeResult, refuse_input, warn_if_replaced},
    vcf::vcf_utils::open_variant_reader,
};
use ruhtsjdk::htsjdk::{
    samtools::util::{IOUtil, Log},
    tribble::{
        AbstractFeatureReader, TribbleException,
        readers::{LineIteratorImpl, PositionalBufferedStream, SynchronousLineReader},
    },
    variant::{
        variantcontext::{Genotype, VariantAttribute, VariantContext},
        vcf::{VCFCodec, VCFCodecError, VCFReader},
    },
};
use rupicard_jdk::java::lang::{double, integer::parseInt, j_str::JStr};
use std::{
    fs::File,
    io::{self, BufWriter, Read, Write},
    path::{self, Path},
};

const CLASS: &str = "picard.arrays.VcfToAdpc";

pub struct VcfToAdpc;

impl VcfToAdpc {
    pub fn doWork(
        vcfs: &[String],
        output: &str,
        samples: &str,
        num_markers: &str,
    ) -> NativeResult<i32> {
        // All preflight failures escape doWork. Exceptions starting with the
        // ADPC writer constructor instead become a logged exit code of one.
        let inputs = IOUtil::unrollFiles(vcfs, IOUtil::VCF_EXTENSIONS)?;
        IOUtil::assertFilesAreReadable(&inputs)?;
        for file in [samples, num_markers, output] {
            IOUtil::assertFileIsWritable(file)?;
        }
        refuse_input(&inputs, output)?;
        for file in [samples, num_markers] {
            warn_if_replaced(&inputs, file);
        }
        let log = lifecycle::log(CLASS);
        let result = IlluminaAdpcFileWriter::new(output).and_then(|mut writer| {
            let converted = Self::convert(&mut writer, &inputs, samples, num_markers, &log);
            // Java closes the writer even when parsing the next sample or
            // writing one of the text files failed. Keep the primary error.
            converted.and(writer.close())
        });
        match result {
            Ok(()) => Ok(0),
            Err(error) if exceptions::is_instance(&*error, "java.lang.Error") => Err(error),
            Err(error) => {
                log.errorWithThrowable(&crate::helpers::uncaught::describe(error.as_ref()), [""]);
                Ok(1)
            }
        }
    }

    fn convert(
        writer: &mut IlluminaAdpcFileWriter,
        inputs: &[path::PathBuf],
        samples: &str,
        num_markers: &str,
        log: &Log,
    ) -> NativeResult<()> {
        let mut names = Vec::new();
        let mut number_of_loci = None;
        for file in inputs {
            let mut reader = open_variant_reader(file, false)?;
            let refill_gzip = AbstractFeatureReader::hasBlockCompressedFileExtension(file)
                && !AbstractFeatureReader::isTabix(&file.to_string_lossy(), None)?;
            // The on-disk order is VCF, sample, then locus. Each sample
            // starts a new iterator even if this reader was exhausted.
            let samples_in_file = reader.getFileHeader().getGenotypeSamples().to_vec();
            for (index, name) in samples_in_file.into_iter().enumerate() {
                let absolute = absolute_path(file.as_ref());
                log.infoLazy(|| {
                    format!("Processing sample: {name} from VCF: {}", absolute.display())
                });
                names.push(name);
                let mut loci = 0i32;
                let rows: Box<dyn Iterator<Item = io::Result<VariantContext>> + '_> = if refill_gzip
                {
                    Box::new(compressed_records(&absolute)?)
                } else {
                    Box::new(reader.iterator()?)
                };
                for item in rows {
                    let context = item?;
                    let score = Self::getContextFloatAttribute(&context, "GC_SCORE")?;
                    let gt=context.getGenotypeByIndex(index as i32)?
                                .ok_or_else(|| exceptions::error("java.lang.NullPointerException", "Cannot invoke \"htsjdk.variant.variantcontext.Genotype.isCalled()\" because \"genotype\" is null"))?;
                    let call = Self::getIlluminaGenotype(gt, &context)?;
                    let x = Self::getUnsignedShortAttributeAsInt(gt, "X")?;
                    let y = Self::getUnsignedShortAttributeAsInt(gt, "Y")?;
                    let nx = Self::getFloatAttribute(gt, "NORMX")?;
                    let ny = Self::getFloatAttribute(gt, "NORMY")?;
                    writer.write(&Record::new(x, y, nx, ny, score, call))?;
                    loci = loci.wrapping_add(1);
                }
                if loci == 0 {
                    return Err(exceptions::error(
                        "picard.PicardException",
                        format!("Found no records in VCF' {}'", absolute.display()),
                    )
                    .into());
                }
                if let Some(previous) = number_of_loci {
                    if previous != loci {
                        return Err(exceptions::error(
                            "picard.PicardException",
                            "VCFs have differing number of loci",
                        )
                        .into());
                    }
                } else {
                    number_of_loci = Some(loci);
                }
            }
        }
        Self::writeTextToFile(samples, &names.join("\n"))?;
        let count = number_of_loci.map_or_else(|| "null".to_owned(), |n| n.to_string());
        Self::writeTextToFile(num_markers, &count)
    }

    fn writeTextToFile(output: impl AsRef<Path>, text: &str) -> NativeResult<()> {
        let mut writer = BufWriter::new(File::create(output)?);
        writer.write_all(text.as_bytes())?;
        writer.flush()?;
        Ok(())
    }

    fn getIlluminaGenotype(
        genotype: &Genotype,
        context: &VariantContext,
    ) -> NativeResult<IlluminaGenotype> {
        if !genotype.isCalled() {
            return Ok(IlluminaGenotype::NN);
        }
        let a = Self::getStringAttribute(context, "ALLELE_A")?;
        let b = Self::getStringAttribute(context, "ALLELE_B")?;
        let (a, b) = (a.trim_end_matches('*'), b.trim_end_matches('*'));
        let alleles = genotype.getAlleles();
        let [first, second] = alleles else {
            let context = context.toString()?;
            let list = alleles
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(", ");
            return Err(exceptions::error("picard.PicardException", format!("Unexpected number of called alleles in variant context {context} found alleles: [{list}]")).into());
        };
        if first.basesMatchString(a) {
            if second.basesMatchString(a) {
                return Ok(IlluminaGenotype::AA);
            }
            if second.basesMatchString(b) {
                return Ok(IlluminaGenotype::AB);
            }
        } else if first.basesMatchString(b) {
            if second.basesMatchString(a) {
                return Ok(IlluminaGenotype::AB);
            }
            if second.basesMatchString(b) {
                return Ok(IlluminaGenotype::BB);
            }
        }
        Err(exceptions::error(
            "picard.PicardException",
            format!(
                "Error matching called alleles to Illumina alleles.  Context: {}",
                context.toString()?
            ),
        )
        .into())
    }

    fn getUnsignedShortAttributeAsInt(genotype: &Genotype, key: &str) -> NativeResult<i32> {
        let value = Self::getRequiredAttribute(genotype, key)?;
        let n = match value {
            VariantAttribute::Integer(n) => n,
            v => {
                let text = v.to_string();
                match text.parse::<i32>() {
                    Ok(n) => n,
                    Err(_) => parseInt(&JStr::from(text))?,
                }
            }
        };
        if n < 0 {
            return Err(exceptions::error(
                "picard.PicardException",
                format!("Value for key {key} ({n}) is <= 0!  Invalid value for unsigned int"),
            )
            .into());
        }
        if n > i32::from(u16::MAX) {
            lifecycle::log(CLASS)
                .warnLazy(|| format!("Value for key {key} ({n}) is > 65535 (truncating it)"));
            return Ok(i32::from(u16::MAX));
        }
        Ok(n)
    }

    fn getFloatAttribute(genotype: &Genotype, key: &str) -> NativeResult<Option<f32>> {
        match genotype.getAnyAttribute(key) {
            None | Some(VariantAttribute::Null) => Ok(None),
            Some(VariantAttribute::String(s)) if s == "?" => Ok(None),
            Some(value) => Ok(Some(as_float(&value)?)),
        }
    }

    fn getRequiredAttribute(genotype: &Genotype, key: &str) -> NativeResult<VariantAttribute> {
        genotype.getAnyAttribute(key).filter(|v|!matches!(v,VariantAttribute::Null)).ok_or_else(||
            exceptions::error("picard.PicardException", format!("Unable to find attribute {key} in VCF Genotype field.  Is this an Arrays VCF file?")).into())
    }

    fn getContextFloatAttribute(context: &VariantContext, key: &str) -> NativeResult<f32> {
        as_float(Self::getRequiredContextAttribute(context, key)?)
    }

    fn getStringAttribute(context: &VariantContext, key: &str) -> NativeResult<String> {
        Ok(Self::getRequiredContextAttribute(context, key)?.to_string())
    }

    fn getRequiredContextAttribute<'a>(
        context: &'a VariantContext,
        key: &str,
    ) -> NativeResult<&'a VariantAttribute> {
        context
            .getAttribute(key)
            .filter(|v| !matches!(v, VariantAttribute::Null))
            .ok_or_else(|| {
                exceptions::error(
                    "picard.PicardException",
                    format!("Unable to find attribute {key} in VCF.  Is this an Arrays VCF file?"),
                )
                .into()
            })
    }
}

fn as_float(value: &VariantAttribute) -> NativeResult<f32> {
    let text;
    let value = match value {
        VariantAttribute::Float(v) => return Ok(*v),
        VariantAttribute::String(s) => s.as_str(),
        VariantAttribute::Double(v) => {
            text = double::toString(*v);
            &text
        }
        v => {
            text = v.to_string();
            &text
        }
    };
    let trimmed = value.trim_matches(|c: char| c <= ' ');
    let number = trimmed
        .strip_suffix(['d', 'D', 'f', 'F'])
        .unwrap_or(trimmed);
    let body = number.strip_prefix(['+', '-']).unwrap_or(number);
    if body.starts_with(|c: char| c.is_ascii_digit() || c == '.')
        && let Ok(n) = number.parse::<f32>()
    {
        return Ok(n);
    }
    // Let the native JDK parser reject malformed strings and validate
    // signed special values and hex literals, including type suffixes.
    let checked = double::parseDouble(&JStr::from(value))?;
    let Some(hex) = body.strip_prefix("0x").or_else(|| body.strip_prefix("0X")) else {
        return Ok(checked as f32);
    };
    // For hexadecimal literals round once to binary32. Casting a rounded
    // binary64 midpoint would lose a non-zero tail just beyond the midpoint.
    let (mantissa, exponent) = hex
        .split_once(['p', 'P'])
        .expect("validated hexadecimal exponent");
    let digits = exponent.strip_prefix(['+', '-']).unwrap_or(exponent);
    let magnitude = digits.bytes().fold(0i64, |n, d| {
        n.saturating_mul(10).saturating_add(i64::from(d - b'0'))
    });
    let mut scale = if exponent.starts_with('-') {
        -magnitude
    } else {
        magnitude
    };
    let (mut significant, mut fractional) = (0u32, false);
    for ch in mantissa.chars() {
        if ch == '.' {
            fractional = true;
            continue;
        }
        let digit = ch.to_digit(16).expect("validated hexadecimal digit");
        if fractional {
            scale = scale.saturating_sub(4);
        }
        if significant < 1 << 28 {
            significant = (significant << 4) | digit;
        } else {
            scale = scale.saturating_add(4);
            significant |= u32::from(digit != 0);
        }
    }
    let power = f64::from_bits(((scale.clamp(-200, 200) + 1023) as u64) << 52);
    let n = (f64::from(significant) * power) as f32;
    Ok(if number.starts_with('-') { -n } else { n })
}

// The non-tabix Java reader fills the entire byte request across gzip
// members. RuHTSJDK's Read implementation may return just the buffered
// prefix. Its readBytes entry point instead preserves Java's fill-or-EOF
// behavior, so a failing refill never exposes any bytes from that refill.
struct Refill<R: Read>(PositionalBufferedStream<R>);

impl<R: Read> Read for Refill<R> {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        Ok(self.0.readBytes(buffer)?.max(0) as usize)
    }
}

fn compressed_records(
    path: &Path,
) -> io::Result<impl Iterator<Item = io::Result<VariantContext>> + use<>> {
    let input = IOUtil::openGzipFileForReading(path).map_err(io::Error::other)?;
    let input = Refill(PositionalBufferedStream::new(input));
    // SynchronousLineReader requests 8192 bytes per refill. LineIteratorImpl
    // fetches one line ahead before returning a line to the VCF codec.
    let mut lines = LineIteratorImpl::new(SynchronousLineReader::new(input));
    let mut codec = VCFCodec::new();
    codec
        .readActualHeader(&mut lines)
        .map_err(io::Error::other)?;
    let file = path.to_owned();
    let mut decoded = lines.filter_map(move |line| {
        line.and_then(|s| codec.decode(&s).map_err(|error| codec_error(&file, error)))
            .transpose()
    });
    // Tribble WFIterator additionally decodes the next feature before
    // handing the current feature to the caller. Propagate that failure
    // in place of the current feature, retaining only completed ADPC rows.
    let mut current = decoded.next().transpose()?;
    Ok(std::iter::from_fn(move || {
        let record = current.take()?;
        Some(decoded.next().transpose().map(|next| {
            current = next;
            record
        }))
    }))
}

/// Tribble's iterator names the file in the errors of the codec.
fn codec_error(file: &Path, error: VCFCodecError) -> io::Error {
    let message = error.to_string();
    let mut error = match error.className() {
        "htsjdk.tribble.TribbleException" => TribbleException::new(message),
        "htsjdk.tribble.TribbleException$InternalCodecException" => {
            TribbleException::internalCodecException(message)
        }
        _ => return io::Error::other(error),
    };
    error.setSource(path_uri(file).ok().as_deref());
    io::Error::other(error)
}
