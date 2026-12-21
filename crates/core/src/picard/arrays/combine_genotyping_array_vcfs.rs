//! Port of picard.arrays.CombineGenotypingArrayVcfs.
#![allow(non_snake_case)]

use crate::picard::{
    cmdline::command_line_program::NativeResult, vcf::vcf_utils::open_variant_reader,
};
use ruhtsjdk::htsjdk::{
    samtools::util::{FileExtensions, IOUtil, Log, ProgressLogger},
    variant::{
        variantcontext::{
            GenotypesContext, VariantAttribute, VariantContext, VariantContextBuilder,
            VariantContextUtils,
            writer::{Options, VariantContextWriterBuilder},
        },
        vcf::{VCFFileReader, VCFHeader, VCFReader, VCFUtils},
    },
};
use std::{collections::HashSet, path};

const CLASS: &str = "picard.arrays.CombineGenotypingArrayVcfs";

const SAMPLE_SPECIFIC: &[&str] = &[
    "pipelineVersion",
    "analysisVersionNumber",
    "autocallDate",
    "autocallGender",
    "chipWellBarcode",
    "expectedGender",
    "fingerprintGender",
    "gtcCallRate",
    "imagingDate",
    "p95Green",
    "p95Red",
    "sampleAlias",
    "scannerName",
    "Biotin(Bgnd)",
    "Biotin(High)",
    "DNP(Bgnd)",
    "DNP(High)",
    "Extension(A)",
    "Extension(C)",
    "Extension(G)",
    "Extension(T)",
    "Hyb(High)",
    "Hyb(Low)",
    "Hyb(Medium)",
    "NP(A)",
    "NP(C)",
    "NP(G)",
    "NP(T)",
    "NSB(Bgnd)Blue",
    "NSB(Bgnd)Green",
    "NSB(Bgnd)Purple",
    "NSB(Bgnd)Red",
    "Restore",
    "String(MM)",
    "String(PM)",
    "TargetRemoval",
    "fileDate",
];

pub struct CombineGenotypingArrayVcfs {
    pub create_index: bool,
}

impl Default for CombineGenotypingArrayVcfs {
    fn default() -> Self {
        Self::new()
    }
}

impl CombineGenotypingArrayVcfs {
    pub fn new() -> Self {
        Self { create_index: true }
    }

    pub fn doWork(&self, inputs: &[String], output: &str, create_index: bool) -> NativeResult<i32> {
        let log = Log::getInstance(CLASS);
        log.info(["Checking inputs."]);
        let mut progress = ProgressLogger::withFrequency(log, 10_000)?;
        let files = IOUtil::unrollFiles(inputs, FileExtensions::VCF_LIST)
            .map_err(|e| format!("{}: {e}", e.className()))?;
        IOUtil::assertFilesAreReadable(&files).map_err(|e| format!("{}: {e}", e.className()))?;
        IOUtil::assertFileIsWritable(output).map_err(|e| format!("{}: {e}", e.className()))?;
        let first = files
            .first()
            .ok_or("java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0")?;
        let dictionary = VCFFileReader::getSequenceDictionary(first)?;
        let mut samples = Vec::new();
        let mut seen = HashSet::new();
        // The source HashSet contains distinct header objects. Retain input
        // order rather than trying to manufacture VM-specific identity hashes.
        let mut headers = Vec::with_capacity(files.len());
        // Each cursor borrows a stable reader slot. Constructing it immediately
        // preserves first-record failure priority over opening the next file.
        let mut readers = Vec::with_capacity(files.len());
        readers.resize_with(files.len(), || None);
        let mut cursors = Vec::with_capacity(files.len());
        for (file, slot) in files.iter().zip(&mut readers) {
            let reader = slot.insert(open_variant_reader(file, false)?);
            let header = reader.getFileHeader();
            for name in header.getSampleNamesInOrder().unwrap_or_default() {
                if !seen.insert(name.clone()) {
                    return Err(format!("java.lang.IllegalArgumentException: Input file {} contains a sample entry ({name}) that appears in another input file.",path::absolute(file)?.display()).into());
                }
                samples.push(name.clone());
            }
            headers.push(header.clone());
            cursors.push(reader.iterator()?);
        }
        if create_index && dictionary.is_none() {
            return Err("picard.PicardException: A sequence dictionary must be available (either through the input file or by setting it explicitly) when creating indexed output.".into());
        }
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setOutputFile(output)?
            .setReferenceDictionary(dictionary);
        // The original enables indexing explicitly but does not unset the
        // builder's index-on-the-fly default when CREATE_INDEX is false.
        if create_index {
            builder.setOption(Options::INDEX_ON_THE_FLY);
        }
        let mut writer = builder.build()?;
        let result = (|| -> NativeResult<i32> {
            let mut lines = VCFUtils::smartMergeHeaders(&mut headers, false)
                .map_err(|e| format!("{}: {e}", e.className()))?;
            lines.retain(|line| !SAMPLE_SPECIFIC.contains(&line.getKey()));
            let header = VCFHeader::fromMetaDataAndSamples(lines, samples)?;
            writer.writeHeader(&header)?;
            let mut records = Vec::with_capacity(cursors.len());
            loop {
                records.clear();
                // Even after a cursor is exhausted, try all remaining cursors
                // once. A decoding error preempts the count mismatch.
                for (cursor, file) in cursors.iter_mut().zip(&files) {
                    if cursor.hasNext() {
                        let next = cursor.next().ok_or("java.util.NoSuchElementException")?;
                        records.push(next.map_err(|e| read_error(file, e))?);
                    }
                }
                if records.is_empty() {
                    break;
                }
                if records.len() != cursors.len() {
                    return Err(
                        "picard.PicardException: Mismatch in number of variants among input VCFs"
                            .into(),
                    );
                }
                progress.recordPosition(Some(records[0].getContig()), records[0].getStart());
                if let Some(vc) = Self::merge(records.as_slice())? {
                    writer.add(vc)?;
                }
            }
            Ok(0)
        })();
        // try-with-resources finalizes both the output prefix and its index
        // on a failed merge. A close error cannot replace the primary error.
        let closed = writer.close();
        let status = result?;
        closed?;
        Ok(status)
    }

    pub fn merge<'a>(
        contexts: impl Into<Option<&'a [VariantContext]>>,
    ) -> NativeResult<Option<VariantContext>> {
        let records = contexts.into().unwrap_or_default();
        let Some(first) = records.first() else {
            return Ok(None);
        };
        let mut filters = HashSet::new();
        let mut depth = 0i32;
        let mut quality = VariantContext::NO_LOG10_PERROR;
        let mut filters_applied = false;
        let mut genotypes = GenotypesContext::create();
        let attributes = first.getAttributes();

        for record in records {
            if record.getStart() != first.getStart() || record.getContig() != first.getContig() {
                return Err("picard.PicardException: Mismatch in loci among input VCFs".into());
            }
            if record.getID() != first.getID() {
                return Err("picard.PicardException: Mismatch in ID field among input VCFs".into());
            }
            if record.getReference() != first.getReference() {
                return Err(
                    "picard.PicardException: Mismatch in REF allele among input VCFs".into(),
                );
            }
            Self::checkThatAllelesMatch(record, first)?;
            genotypes.addAll(record.getGenotypes().iterator()?.as_slice())?;
            if quality == VariantContext::NO_LOG10_PERROR {
                quality = record.getLog10PError();
            }
            filters.extend(record.getFilters().iter().map(String::as_str));
            filters_applied |= record.filtersWereApplied();
            if record.hasAttribute("DP") {
                depth = depth.wrapping_add(record.getAttributeAsInt("DP", 0)?);
            }

            // This comparison is asymmetric. A key present only in the
            // first input is allowed. DP still participates in comparison.
            let fields = record.getAttributes();
            let mismatch = fields
                .iter()
                .filter(|(key, value)| {
                    !matches!(
                        key.as_str(),
                        "AC" | "AF" | "AN" | "devX_AB" | "devY_AB" | "SOURCE" | "refSNP"
                    ) && !attributes.get(*key).is_some_and(|v| {
                        !matches!(v, VariantAttribute::Null) && equal_info(v, value)
                    })
                })
                .min_by(|(a, _), (b, _)| {
                    // Match Java String buckets for the first failing attribute.
                    let capacity = (fields.len() * 4 / 3 + 1).next_power_of_two();
                    let bucket = |key: &str| {
                        let hash = key
                            .encode_utf16()
                            .fold(0u32, |h, c| h.wrapping_mul(31).wrapping_add(u32::from(c)));
                        (hash ^ (hash >> 16)) as usize & (capacity - 1)
                    };
                    bucket(a)
                        .cmp(&bucket(b))
                        .then_with(|| a.encode_utf16().cmp(b.encode_utf16()))
                });
            if let Some((key, _)) = mismatch {
                if matches!(attributes.get(key), None | Some(VariantAttribute::Null)) {
                    return Err(format!(
                        "picard.PicardException: Attribute '{key}' not found in all VCFs"
                    )
                    .into());
                }
                return Err(format!("picard.PicardException: Values for attribute '{key}' disagrees among input VCFs").into());
            }
        }
        if depth > 0 {
            // getAttributes() is an unmodifiable view. Even replacing the
            // existing depth by the same value fails in the original.
            return Err("java.lang.UnsupportedOperationException".into());
        }
        let mut builder = VariantContextBuilder::new();
        builder
            .source(first.getSource())
            .id(first.getID())
            .loc(
                first.getContig(),
                i64::from(first.getStart()),
                i64::from(first.getEnd()),
            )
            .alleles(first.getAlleles())
            .genotypes(genotypes);
        // attributes() copies keys in UTF-16 order, as in new TreeMap<>(...).
        builder.attributes(attributes);
        VariantContextUtils::calculateChromosomeCountsForBuilder(&mut builder, false)?;
        builder.log10PError(quality);
        if filters_applied {
            let mut names = filters.into_iter().collect::<Vec<_>>();
            names.sort_unstable_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
            builder.filters(names);
        }
        Ok(Some(builder.make()?))
    }

    fn checkThatAllelesMatch(left: &VariantContext, right: &VariantContext) -> NativeResult<()> {
        if left.getReference() != right.getReference() {
            return Err("picard.PicardException: Mismatch in REF allele among input VCFs".into());
        }
        let a = left.getAlternateAlleles();
        let b = right.getAlternateAlleles();
        if a.len() != b.len() {
            return Err(
                "picard.PicardException: Mismatch in ALT allele count among input VCFs".into(),
            );
        }
        if a != b {
            return Err(format!(
                "picard.PicardException: Mismatch in ALT allele among input VCFs for {}.{}",
                left.getContig(),
                left.getStart()
            )
            .into());
        }
        Ok(())
    }
}

fn equal_info(a: &VariantAttribute, b: &VariantAttribute) -> bool {
    use VariantAttribute as V;
    match (a, b) {
        (V::Float(x), V::Float(y)) => x.to_bits() == y.to_bits() || (x.is_nan() && y.is_nan()),
        (V::Double(x), V::Double(y)) => x.to_bits() == y.to_bits() || (x.is_nan() && y.is_nan()),
        (V::Doubles(x), V::Doubles(y)) => {
            x.len() == y.len()
                && x.iter()
                    .zip(y)
                    .all(|(x, y)| x.to_bits() == y.to_bits() || x.is_nan() && y.is_nan())
        }
        (V::List(x), V::List(y)) => {
            x.len() == y.len() && x.iter().zip(y).all(|(x, y)| equal_info(x, y))
        }
        (V::Missing, V::String(s)) | (V::String(s), V::Missing) => s == ".",
        _ => a == b,
    }
}

fn read_error(path: &path::Path, e: std::io::Error) -> String {
    use std::error::Error;
    let mut message = e.to_string();
    let mut next = e.source();
    while let Some(cause) = next {
        message.push_str(": ");
        message.push_str(&cause.to_string());
        next = cause.source();
    }
    format!("{message}, for input source: {}", path.display())
}
