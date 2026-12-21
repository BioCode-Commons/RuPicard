//! Port of `picard/vcf/FixVcfHeader.java` (owner: T05).
// Copyright (c) 2016 Nils Homer. See licenses/picard-LICENSE.txt.

use super::vcf_format_converter::{VariantOutput, copy_records, open_variant_reader};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files, local_path};
use ruhtsjdk::htsjdk::{
    samtools::util::IOUtil,
    variant::{
        variantcontext::{
            Genotype,
            writer::{Options, VariantContextWriterBuilder},
        },
        vcf::{
            VCFFilterHeaderLine, VCFFormatHeaderLine, VCFHeader, VCFHeaderLineCount,
            VCFHeaderLineType, VCFInfoHeaderLine, VCFMetadataLine, VCFReader,
            VCFStandardHeaderLines,
        },
    },
};
use std::{collections::BTreeMap, path::Path};

#[derive(Default)]
pub struct FixVcfHeader;

#[allow(non_snake_case)]
impl FixVcfHeader {
    pub fn customCommandLineValidation(header: Option<&str>, check_first: i32) -> NativeResult<()> {
        if header.is_some() && check_first >= 0 {
            return Err(
                "CHECK_FIRST_N_RECORDS should no be specified when HEADER is specified".into(),
            );
        }
        Ok(())
    }

    pub fn doWork(
        input: &str,
        output: &str,
        header: Option<&str>,
        check_first: i32,
        enforce: bool,
    ) -> NativeResult<i32> {
        Self::customCommandLineValidation(header, check_first)?;
        let input = local_path(input)?;
        IOUtil::assertFileIsReadable(&input)?;
        let header = header.map(local_path).transpose()?;
        if let Some(path) = &header {
            IOUtil::assertFileIsReadable(path)?;
        }

        // The original reader remains untouched until the output pass.
        let mut reader = open_variant_reader(&input, false)?;
        let existing = reader.getFileHeader();
        let out_header = if let Some(path) = &header {
            let mut replacement = open_variant_reader(path, false)?;
            let supplied = replacement.getFileHeader();
            let result = if enforce {
                Self::enforceSameSamples(existing, supplied).map(|()| supplied.clone())
            } else {
                VCFHeader::fromMetaDataAndSamples(
                    supplied.getMetaDataInInputOrder(),
                    existing
                        .getSampleNamesInOrder()
                        .unwrap_or_default()
                        .to_vec(),
                )
                .map_err(Into::into)
            };
            let closed = replacement.close();
            let out = result?;
            closed?;
            out
        } else {
            discover(&input, existing, check_first)?
        };

        // Delay the output check until discovery and sample validation have
        // succeeded. Protect the input files if OUTPUT names an existing alias.
        if Path::new(output).exists() {
            let files = std::iter::once(&input)
                .chain(&header)
                .map(|p| p.to_str().ok_or("Non-UTF8 file name"))
                .collect::<Result<Vec<_>, _>>()?;
            check_files(&files, Some(output))?;
        }
        // FixVcfHeader forces indexing and strict validation even when the
        // general Picard options specify CREATE_INDEX=false or LENIENT.
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setOption(Options::INDEX_ON_THE_FLY)
            .setOutputFile(output)?
            .unsetOption(Options::ALLOW_MISSING_FIELDS_IN_HEADER)
            .setReferenceDictionary(out_header.getSequenceDictionary()?);
        let mut writer = VariantOutput::build(&mut builder, output)?;
        writer.writeHeader(&out_header)?;
        copy_records(&mut reader, &mut writer)?;
        writer.close()?;
        reader.close()?;
        Ok(0)
    }

    fn enforceSameSamples(existing: &VCFHeader, replacement: &VCFHeader) -> NativeResult<()> {
        // Picard compares the sorted lists, regardless of the column order.
        let left = existing.getSampleNamesInOrder().unwrap_or_default();
        let right = replacement.getSampleNamesInOrder().unwrap_or_default();
        if left.len() != right.len() {
            return Err("picard.PicardException: The input VCF had a different # of samples than the input VCF header.".into());
        }
        for (i, (a, b)) in left.iter().zip(right).enumerate() {
            if a != b {
                return Err(format!(
                    "picard.PicardException: Mismatch in the {i}th sample: '{a}' != '{b}'"
                )
                .into());
            }
        }
        Ok(())
    }
}

fn discover(input: &Path, existing: &VCFHeader, check_first: i32) -> NativeResult<VCFHeader> {
    let mut filters = BTreeMap::new();
    let mut infos = BTreeMap::new();
    let mut formats = BTreeMap::new();
    let mut scan = open_variant_reader(input, false)?;
    {
        let mut records = scan.iterator()?;
        for (i, record) in records.by_ref().enumerate() {
            let record = record?;
            for id in record.getFilters() {
                if !existing.hasFilterLine(id) && !filters.contains_key(id) {
                    filters.insert(id.clone(), VCFFilterHeaderLine::new(
                        id, "Missing description: this FILTER line was added by Picard's FixVCFHeader",
                    )?);
                }
            }
            for id in record.getAttributes().keys() {
                if !existing.hasInfoLine(id) && !infos.contains_key(id) {
                    infos.insert(id.clone(), VCFInfoHeaderLine::new(
                        id, VCFHeaderLineCount::UNBOUNDED, VCFHeaderLineType::String,
                        "Missing description: this INFO line was added by Picard's FixVCFHeader",
                    )?);
                }
            }
            for genotype in record.getGenotypes().iterator()? {
                for id in genotype.getExtendedAttributes().into_keys() {
                    if !existing.hasFormatLine(&id) && !formats.contains_key(&id) {
                        let line = VCFFormatHeaderLine::new(
                            &id,
                            VCFHeaderLineCount::UNBOUNDED,
                            VCFHeaderLineType::String,
                            "Missing description: this FORMAT line was added by Picard's FixVCFHeader",
                        )?;
                        formats.insert(id, line);
                    }
                }
            }
            // Zero and negative values both mean a complete discovery pass.
            if check_first > 0 && i + 1 >= check_first as usize {
                break;
            }
        }
        records.close();
    }
    scan.close()?;

    // The set is keyed by full declarations. Distinct descriptions with
    // identical FORMAT IDs can coexist after the standard lines are added.
    let mut lines = existing.getMetaDataInInputOrder();
    let original_count = lines.len();
    VCFStandardHeaderLines::addStandardFormatLines(&mut lines, false, Genotype::PRIMARY_KEYS)?;
    lines.extend(filters.into_values().map(VCFMetadataLine::Filter));
    lines.extend(infos.into_values().map(VCFMetadataLine::Info));
    lines.extend(formats.into_values().map(VCFMetadataLine::Format));

    // Java HashSet traversal is visible in the sequence dictionary stored in
    // a Tribble index. Contig hashes depend only on the VCF fields and index.
    // Keep the canonical version first and retain source order within a bin.
    let initial = ((original_count as f32 / 0.75) as usize + 1).max(16);
    let mut capacity = initial.next_power_of_two();
    while lines.len() > capacity / 4 * 3 {
        capacity *= 2;
    }
    lines[1..].sort_by_cached_key(|line| {
        let hash = line.hashCode() as u32;
        (hash ^ (hash >> 16)) as usize & (capacity - 1)
    });
    Ok(VCFHeader::fromMetaDataAndSamples(
        lines,
        existing
            .getSampleNamesInOrder()
            .unwrap_or_default()
            .to_vec(),
    )?)
}
