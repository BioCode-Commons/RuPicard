//! Port of picard/vcf/UpdateVcfSequenceDictionary.java (owner: T05).

use super::vcf_format_converter::copy_records;
use crate::helpers::exceptions;
use crate::helpers::progress::position_logger;
use crate::picard::cmdline::command_line_program::{
    NativeResult, check_files, check_files_read_before,
};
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
        check_files(&[input, dict], None)?;
        check_files(&[input], Some(output))?;
        check_files_read_before(&[dict], output)?;
        let dictionary = SAMSequenceDictionaryExtractor::extractDictionary(dict)?;
        let mut reader = super::vcf_format_converter::open_variant_reader(input, false)?;
        let mut header = reader.getFileHeader().clone();
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setReferenceDictionary(dictionary.clone())
            .clearOptions()
            .shareInputHeader()
            .modifyOption(Options::INDEX_ON_THE_FLY, create_index)
            .setOutputFile(output)?;
        let mut writer = builder.build()?;

        // Picard calls setSequenceDictionary after opening the output. An
        // absent dictionary must fail at this point even without indexing.
        let dictionary = dictionary.ok_or_else(|| exceptions::error("java.lang.NullPointerException", "Cannot invoke \"htsjdk.samtools.SAMSequenceDictionary.getSequences()\" because \"dictionary\" is null"))?;
        header.setSequenceDictionary(&dictionary)?;
        writer.writeHeader(&header)?;
        copy_records(
            &mut reader,
            &mut writer,
            output,
            position_logger(
                "UpdateVcfSequenceDictionary",
                10_000,
                "Processed",
                "records",
            ),
        )?;
        reader.close()?;
        writer.close()?;
        Ok(0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_inputs_are_looked_at_before_the_output() {
        let folder = std::env::temp_dir();
        let folder = folder.to_str().unwrap();
        // The dictionary is a VCF file that is replaced: here it is a folder.
        let done = UpdateVcfSequenceDictionary::doWork("/none/x.vcf", folder, folder, false);
        let text = done.unwrap_err().to_string();
        let start = "Cannot read non-existent file: ";
        assert!(text.starts_with(start), "{text}");
        let input = std::env::current_exe().unwrap();
        let done =
            UpdateVcfSequenceDictionary::doWork(input.to_str().unwrap(), folder, folder, false);
        let text = done.unwrap_err().to_string();
        let start = "Cannot read file because it is a directory: ";
        assert!(text.starts_with(start), "{text}");
    }
}
