//! Port of picard/vcf/RenameSampleInVcf.java (owner: T05).

use crate::helpers::{arguments::Late, exceptions};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::writer::{Options, VariantContextWriterBuilder},
    vcf::{VCFHeader, VCFReader},
};

#[derive(Default)]
pub struct RenameSampleInVcf;

#[allow(non_snake_case)]
impl RenameSampleInVcf {
    /// A null `new_name` fails when the header is written, and the output stays empty.
    pub fn doWork(
        input: &str,
        output: &str,
        old: Option<&str>,
        new_name: Late<&str>,
        create_index: bool,
    ) -> NativeResult<i32> {
        check_files(&[input], Some(output))?;
        let mut reader = super::vcf_format_converter::open_variant_reader(input, false)?;
        let header = reader.getFileHeader();
        let samples = header.getGenotypeSamples();
        if samples.len() > 1 {
            return Err(exceptions::error(
                "java.lang.IllegalArgumentException",
                "Input VCF must be single-sample.",
            )
            .into());
        }
        // A sites-only input reaches get(0) only if an old name was supplied.
        if let Some(old) = old {
            let actual = samples.first().ok_or_else(|| {
                exceptions::error(
                    "java.lang.IndexOutOfBoundsException",
                    "Index 0 out of bounds for length 0",
                )
            })?;
            if actual != old {
                return Err(exceptions::error(
                    "java.lang.IllegalArgumentException",
                    format!("Input VCF did not contain expected sample. Contained: {actual}"),
                )
                .into());
            }
        }
        let mut options = VariantContextWriterBuilder::defaultOptions();
        if create_index {
            options.insert(Options::INDEX_ON_THE_FLY);
        } else {
            options.remove(&Options::INDEX_ON_THE_FLY);
        }
        let renamed = VCFHeader::fromMetaDataAndSamples(
            header.getMetaDataInInputOrder(),
            vec![new_name.clone().unwrap_or_default().to_owned()],
        )?;
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setOptions(options)
            .setOutputFile(output)?
            .setReferenceDictionary(renamed.getSequenceDictionary()?);
        let mut writer = builder.build()?;
        new_name?;
        writer.writeHeader(&renamed)?;
        // Only the header changes. Pass the lazy genotype payload through.
        for record in reader.iterator()? {
            writer.add(record?)?;
        }
        writer.close()?;
        reader.close()?;
        Ok(0)
    }
}
