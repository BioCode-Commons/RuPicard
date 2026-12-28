//! Port of `picard/vcf/SplitVcfs.java` (owner: T05).

use super::{
    make_sites_only_vcf::MISSING_DICTIONARY,
    vcf_format_converter::{CopyInput, VariantOutput},
};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files, local_path};
use ruhtsjdk::htsjdk::{
    samtools::SamReaderFactory,
    variant::{
        variantcontext::{
            VariantType,
            writer::{Options, VariantContextWriterBuilder},
        },
        vcf::VCFSiteRecord,
    },
};

// Plain sites contain either a single validated sequence ALT or a dot.
// Keep the general classifier for all other records.
fn site_type(record: &VCFSiteRecord) -> NativeResult<VariantType> {
    let site = match record {
        VCFSiteRecord::Parsed(context) => return Ok(context.getType()),
        VCFSiteRecord::Plain(site) => site,
    };
    let mut fields = site.text().split('\t').skip(3);
    if let (Some(reference), Some(alternate)) = (fields.next(), fields.next()) {
        if alternate == "." {
            return Ok(VariantType::NO_VARIATION);
        }
        if !alternate.is_empty()
            && alternate
                .bytes()
                .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'N'))
        {
            return Ok(if reference.len() != alternate.len() {
                VariantType::INDEL
            } else if reference.len() == 1 {
                VariantType::SNP
            } else {
                VariantType::MNP
            });
        }
    }
    Ok(site.materialize()?.getType())
}

pub struct SplitVcfs {
    pub create_index: bool,
    pub reference_sequence: Option<String>,
}

impl Default for SplitVcfs {
    fn default() -> Self {
        Self::new()
    }
}

#[allow(non_snake_case)]
impl SplitVcfs {
    pub fn new() -> Self {
        Self {
            create_index: true,
            reference_sequence: None,
        }
    }

    pub fn doWork(
        &self,
        input: &str,
        snp: &str,
        indel: &str,
        dict: Option<&str>,
        strict: bool,
    ) -> NativeResult<i32> {
        let path = local_path(input)?;
        let input = path.to_str().ok_or("Non-UTF8 file name")?;
        check_files(&[input], None)?;
        let text = CopyInput::text_output(snp) && CopyInput::text_output(indel);
        let mut reader = CopyInput::open(&path, text, false)?;
        let header = reader.header();
        // An explicit dictionary is read even when indexing is disabled.
        // It is used by the writers without replacing either output header.
        let dictionary = if let Some(dict) = dict {
            let reference = self
                .reference_sequence
                .as_deref()
                .map(local_path)
                .transpose()?;
            let sam_header = SamReaderFactory::makeDefault()
                .referenceSequenceNullable(reference.as_deref())?
                .getFileHeaderPath(local_path(dict)?)?;
            Some(sam_header.getSequenceDictionary().clone())
        } else {
            header.getSequenceDictionary()?
        };
        if self.create_index && dictionary.is_none() {
            return Err(MISSING_DICTIONARY.into());
        }

        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setReferenceDictionary(dictionary)
            .clearOptions()
            .modifyOption(Options::INDEX_ON_THE_FLY, self.create_index);
        check_files(&[input], Some(snp))?;
        builder.setOutputFile(snp)?;
        let mut snp_writer = VariantOutput::build(&mut builder, snp)?;
        check_files(&[input], Some(indel))?;
        builder.setOutputFile(indel)?;
        let mut indel_writer = VariantOutput::build(&mut builder, indel)?;
        snp_writer.writeHeader(header)?;
        indel_writer.writeHeader(header)?;

        {
            let mut iterator = reader.iterator()?;
            for record in iterator.by_ref() {
                let context = record?;
                let kind = site_type(&context)?;
                if kind == VariantType::INDEL {
                    indel_writer.add_site_record(context)?;
                } else if kind == VariantType::SNP {
                    snp_writer.add_site_record(context)?;
                } else if strict {
                    return Err(format!(
                        "java.lang.IllegalStateException: Found a record with type {}",
                        kind.name()
                    )
                    .into());
                }
            }
            iterator.close();
        }
        reader.close()?;
        snp_writer.close()?;
        indel_writer.close()?;
        Ok(0)
    }
}
