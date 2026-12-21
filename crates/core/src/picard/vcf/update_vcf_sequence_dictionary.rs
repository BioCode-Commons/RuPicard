//! Port of picard/vcf/UpdateVcfSequenceDictionary.java (owner: T05).

use super::vcf_format_converter::{VariantOutput, copy_records};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::variant::{
    utils::SAMSequenceDictionaryExtractor,
    variantcontext::writer::{Options, VariantContextWriterBuilder},
    vcf::VCFReader,
};

#[derive(Default)]
pub struct UpdateVcfSequenceDictionary;

#[allow(non_snake_case)]
impl UpdateVcfSequenceDictionary {
    pub fn doWork(input: &str, output: &str, dict: &str, create_index: bool) -> NativeResult<i32> {
        check_files(&[input, dict], Some(output))?;
        let dictionary = SAMSequenceDictionaryExtractor::extractDictionary(dict)?;
        let mut reader = super::vcf_format_converter::open_variant_reader(input, false)?;
        let mut header = reader.getFileHeader().clone();
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setReferenceDictionary(dictionary.clone())
            .clearOptions()
            .modifyOption(Options::INDEX_ON_THE_FLY, create_index)
            .setOutputFile(output)?;
        let mut writer = VariantOutput::build(&mut builder, output)?;

        // Picard calls setSequenceDictionary after opening the output. An
        // absent dictionary must fail at this point even without indexing.
        let dictionary = dictionary.ok_or(
            "java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.SAMSequenceDictionary.getSequences()\" because \"dictionary\" is null",
        )?;
        header.setSequenceDictionary(&dictionary)?;
        writer.writeHeader(&header)?;
        copy_records(&mut reader, &mut writer)?;
        reader.close()?;
        writer.close()?;
        Ok(0)
    }
}
