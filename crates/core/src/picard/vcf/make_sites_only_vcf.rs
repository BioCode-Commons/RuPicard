//! Port of `picard/vcf/MakeSitesOnlyVcf.java` (owner: T05).

use super::vcf_format_converter::{VariantOutput, check_compressed_header, open_variant_reader};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{
        GenotypesContext, VariantContext, VariantContextBuilder,
        writer::{Options, VariantContextWriterBuilder},
    },
    vcf::{
        VCFCodec, VCFFileReader, VCFHeader, VCFProjectedInfo, VCFReader, VCFSelectedSamples,
        VCFSiteRecord,
    },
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
struct SitesCodec(VCFCodec, Option<VCFProjectedInfo>);

#[allow(non_snake_case)]
impl FeatureCodec for SitesCodec {
    type Record = VCFSiteRecord;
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
        let header = AsciiFeatureCodec::readActualHeader(&mut self.0, source)?;
        self.1 = header.clone().and_then(VCFProjectedInfo::new);
        if let Some(plan) = self.1.as_mut() {
            plan.enable_picard_copy();
        }
        Ok(header)
    }

    fn decodeIterator(
        &mut self,
        source: &mut dyn LineIterator,
    ) -> io::Result<Option<Self::Record>> {
        self.decodeLineBuffer(&mut source.nextLine()?)
    }

    fn decodeLineBuffer(&mut self, line: &mut String) -> io::Result<Option<Self::Record>> {
        if let Some(plan) = &mut self.1
            && let Some(site) = plan.takeProjectedBuffer(&mut self.0, line)
        {
            return Ok(Some(site));
        }
        self.decodeLine(line)
    }

    fn decodeLine(&mut self, line: &str) -> io::Result<Option<Self::Record>> {
        if !self
            .0
            .getHeader()
            .is_some_and(VCFHeader::samplesWereAlreadySorted)
        {
            // Unsorted samples require eager validation, including failures.
            return Ok(self.0.decodeLine(line)?.map(VCFSiteRecord::parsed));
        }
        self.0
            .decodeLoc(line)
            .map(|record| record.map(VCFSiteRecord::parsed))
            .map_err(|error| {
                // Keep Tribble diagnostics eligible for source URI annotation.
                match error.className() {
                    "htsjdk.tribble.TribbleException" => {
                        io::Error::other(TribbleException::new(error.to_string()))
                    }
                    "htsjdk.tribble.TribbleException$InternalCodecException" => io::Error::other(
                        TribbleException::internalCodecException(error.to_string()),
                    ),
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
                SitesCodec(VCFCodec::new(), None),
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
                    match record? {
                        VCFSiteRecord::Parsed(site) if !sorted => {
                            writer.add(Self::subsetToSamplesWithOriginalAnnotations(
                                *site, &samples, true,
                            )?)?;
                        }
                        site => writer.add_site_record(site)?,
                    }
                }
                iterator.close();
            }
            reader.close()?;
            writer.close()?;
            return Ok(0);
        }
        if text_vcf
            && !samples.is_empty()
            && (output.ends_with(".vcf") || output.ends_with(".vcf.gz"))
        {
            let path = Path::new(input);
            let mut reader = VCFFileReader::openSites(path)?;
            check_compressed_header(path)?;
            let header = Arc::clone(reader.getHeader().expect("checked input header"));
            let mut writer = self.openWriter(&header, output, &mut samples)?;
            let selection = VCFSelectedSamples::new(header, &samples);
            {
                let mut rows = reader.iterator()?;
                for row in rows.by_ref() {
                    let context = match row? {
                        VCFSiteRecord::Parsed(vc) => *vc,
                        VCFSiteRecord::Plain(mut site) => {
                            if selection
                                .as_ref()
                                .is_some_and(|plan| plan.retain(&mut site))
                            {
                                writer.add_site_record(VCFSiteRecord::Plain(site))?;
                                continue;
                            }
                            site.materialize()?
                        }
                    };
                    writer.add(Self::subsetToSamplesWithOriginalAnnotations(
                        context, &samples, true,
                    )?)?;
                }
                rows.close();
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
                    Self::subsetToSamplesWithOriginalAnnotations(record?, &samples, text_vcf)?;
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
        if !self.create_index && !Path::new(output).try_exists().unwrap_or(true) {
            builder.prepare_unindexed_bgzf();
        }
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
        context: VariantContext,
        samples: &[&str],
        text_vcf: bool,
    ) -> NativeResult<VariantContext> {
        // Preserve all INFO annotations even when removing or subsetting calls.
        // Keep the binary codec's explicit allele validation.
        let alleles = (!text_vcf).then(|| context.getAlleles().to_vec());
        let calls = if samples.is_empty() {
            None
        } else {
            let mut kept = Vec::with_capacity(samples.len().min(context.getNSamples() as usize));
            for &sample in samples {
                if let Some(call) = context.getGenotypes().getBySample(sample)? {
                    kept.push(call.clone());
                }
            }
            let calls = GenotypesContext::fromGenotypes(kept);
            if text_vcf {
                return Ok(context.withGenotypesOwned(calls)?);
            }
            Some(calls)
        };
        let mut builder = VariantContextBuilder::fromOwnedVariant(context);
        if let Some(alleles) = alleles {
            builder.alleles(alleles);
        }
        builder.genotypes(calls);
        Ok(builder.makeOwned()?)
    }
}
