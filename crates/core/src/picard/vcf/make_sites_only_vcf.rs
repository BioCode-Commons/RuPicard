//! Port of `picard/vcf/MakeSitesOnlyVcf.java` (owner: T05).

use super::vcf_format_converter::VariantOutput;
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{
        VariantContext, VariantContextBuilder,
        writer::{Options, VariantContextWriterBuilder},
    },
    vcf::{VCFHeader, VCFReader},
};

pub(super) const MISSING_DICTIONARY: &str = "picard.PicardException: A sequence dictionary must be available (either through the input file or by setting it explicitly) when creating indexed output.";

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
        let mut reader = super::vcf_format_converter::open_variant_reader(input, false)?;
        let metadata = VCFHeader::fromMetaData(reader.getFileHeader().getMetaDataInInputOrder());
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
        {
            let mut iterator = reader.iterator()?;
            for record in iterator.by_ref() {
                let site = Self::subsetToSamplesWithOriginalAnnotations(&record?, &samples)?;
                writer.add(site)?;
            }
            iterator.close();
        }
        reader.close()?;
        writer.close()?;
        Ok(0)
    }

    fn subsetToSamplesWithOriginalAnnotations(
        context: &VariantContext,
        samples: &[&str],
    ) -> NativeResult<VariantContext> {
        // Preserve every original allele and INFO annotation, including AN, AC and AF.
        let mut builder = VariantContextBuilder::fromVariant(context);
        let kept = context
            .getGenotypes()
            .subsetToSamples(samples.iter().copied())?;
        builder
            .alleles(context.getAlleles().to_vec())
            .genotypes(kept);
        Ok(builder.makeOwned()?)
    }
}
