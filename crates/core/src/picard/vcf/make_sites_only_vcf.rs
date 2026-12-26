//! Port of `picard/vcf/MakeSitesOnlyVcf.java` (owner: T05).

use super::vcf_format_converter::{VariantOutput, check_compressed_header, open_variant_reader};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{
        GenotypesContext, VariantContext, VariantContextBuilder,
        writer::{Options, VariantContextWriterBuilder},
    },
    vcf::{VCFCodec, VCFFileReader, VCFHeader, VCFReader},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    tribble::{
        AbstractFeatureReader, AsciiFeatureCodec, FeatureCodec, TribbleException,
        index::tabix::TabixFormat, readers::LineIterator,
    },
};
use std::{
    io::{self, Read},
    path::Path,
    sync::Arc,
};

pub(super) const MISSING_DICTIONARY: &str = "picard.PicardException: A sequence dictionary must be available (either through the input file or by setting it explicitly) when creating indexed output.";

// A sorted sample header allows lazy genotypes. If the user requests
// none, decodeLoc performs the same column and site checks without
// retaining the genotype string or its deferred decoder.
struct SitesCodec(VCFCodec);

#[allow(non_snake_case)]
impl FeatureCodec for SitesCodec {
    type Record = VariantContext;
    type Header = Arc<VCFHeader>;
    type Source<R: Read> = <VCFCodec as FeatureCodec>::Source<R>;
    type IndexableSource<R: Read> = <VCFCodec as FeatureCodec>::IndexableSource<R>;

    fn getFeatureType(&self) -> &'static str {
        self.0.getFeatureType()
    }
    fn canDecode(&self, path: &str) -> bool {
        self.0.canDecode(path)
    }
    fn getTabixFormat(&self) -> Result<TabixFormat, TribbleException> {
        FeatureCodec::getTabixFormat(&self.0)
    }
}

#[allow(non_snake_case)]
impl AsciiFeatureCodec for SitesCodec {
    fn readActualHeader(
        &mut self,
        source: &mut dyn LineIterator,
    ) -> io::Result<Option<Self::Header>> {
        AsciiFeatureCodec::readActualHeader(&mut self.0, source)
    }

    fn decodeLine(&mut self, line: &str) -> io::Result<Option<VariantContext>> {
        if !self
            .0
            .getHeader()
            .is_some_and(VCFHeader::samplesWereAlreadySorted)
        {
            // Unsorted samples require eager validation, including failures.
            return self.0.decodeLine(line);
        }
        self.0.decodeLoc(line).map_err(|error| {
            // Keep Tribble diagnostics eligible for source URI annotation.
            match error.className() {
                "htsjdk.tribble.TribbleException" => {
                    io::Error::other(TribbleException::new(error.to_string()))
                }
                "htsjdk.tribble.TribbleException$InternalCodecException" => {
                    io::Error::other(TribbleException::internalCodecException(error.to_string()))
                }
                _ => io::Error::other(error),
            }
        })
    }
}

pub struct MakeSitesOnlyVcf {
    pub create_index: bool,
}

impl Default for MakeSitesOnlyVcf {
    fn default() -> Self {
        Self::new()
    }
}

#[allow(non_snake_case)]
impl MakeSitesOnlyVcf {
    pub fn new() -> Self {
        Self { create_index: true }
    }

    pub fn doWork(&self, input: &str, output: &str, mut samples: Vec<&str>) -> NativeResult<i32> {
        check_files(&[input], Some(output))?;
        let text_vcf = !VCFFileReader::isBCF(input);
        if samples.is_empty()
            && text_vcf
            && let Some(path) = std::path::absolute(input)?.to_str()
        {
            let path = HtsPath::new(path)?;
            let mut reader = AbstractFeatureReader::getFeatureReaderWithRequirement(
                path.getURIString(),
                SitesCodec(VCFCodec::new()),
                false,
            )?;
            let header = reader
                .getHeader()
                .ok_or_else(|| TribbleException::invalidHeader("No VCF header found"))?;
            check_compressed_header(Path::new(input))?;
            let sorted = header.samplesWereAlreadySorted();
            let mut writer = self.openWriter(header, output, &mut samples)?;
            {
                let mut iterator = reader.iterator()?;
                for record in iterator.by_ref() {
                    let site = record?;
                    if sorted {
                        writer.add(site)?;
                    } else {
                        writer.add(Self::subsetToSamplesWithOriginalAnnotations(
                            &site, &samples, true,
                        )?)?;
                    }
                }
                iterator.close();
            }
            reader.close()?;
            writer.close()?;
            return Ok(0);
        }
        let mut reader = open_variant_reader(input, false)?;
        let mut writer = self.openWriter(reader.getFileHeader(), output, &mut samples)?;
        {
            let mut iterator = reader.iterator()?;
            for record in iterator.by_ref() {
                let site =
                    Self::subsetToSamplesWithOriginalAnnotations(&record?, &samples, text_vcf)?;
                writer.add(site)?;
            }
            iterator.close();
        }
        reader.close()?;
        writer.close()?;
        Ok(0)
    }

    fn openWriter(
        &self,
        input_header: &VCFHeader,
        output: &str,
        samples: &mut Vec<&str>,
    ) -> NativeResult<VariantOutput> {
        let metadata = VCFHeader::fromMetaData(input_header.getMetaDataInInputOrder());
        let dictionary = metadata.getSequenceDictionary()?;
        if self.create_index && dictionary.is_none() {
            return Err(MISSING_DICTIONARY.into());
        }

        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setOutputFile(output)?
            .setReferenceDictionary(dictionary)
            .modifyOption(Options::INDEX_ON_THE_FLY, self.create_index);
        let mut writer = VariantOutput::build(&mut builder, output)?;

        // Picard receives a TreeSet, including requested samples absent from the input.
        samples.sort_unstable_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
        samples.dedup();
        let header = VCFHeader::fromMetaDataAndSamples(
            metadata.getMetaDataInInputOrder(),
            samples.iter().map(|s| (*s).to_owned()).collect(),
        )?;
        writer.writeHeader(&header)?;
        Ok(writer)
    }

    fn subsetToSamplesWithOriginalAnnotations(
        context: &VariantContext,
        samples: &[&str],
        text_vcf: bool,
    ) -> NativeResult<VariantContext> {
        // Preserve every original allele and INFO annotation, including AN, AC and AF.
        let mut builder = VariantContextBuilder::fromVariant(context);
        // fromVariant already copied the original alleles. Only the binary
        // codec can supply alleles not checked by the text reader.
        if !text_vcf {
            builder.alleles(context.getAlleles().to_vec());
        }
        if samples.is_empty() {
            builder.noGenotypes();
        } else {
            // The requested names were sorted and deduplicated once above.
            // Keep the original lookup order, including absent sample names.
            let mut kept = Vec::with_capacity(samples.len().min(context.getNSamples() as usize));
            for &sample in samples {
                if let Some(call) = context.getGenotypes().getBySample(sample)? {
                    kept.push(call.clone());
                }
            }
            builder.genotypes(GenotypesContext::fromGenotypes(kept));
        }
        Ok(builder.makeOwned()?)
    }
}
