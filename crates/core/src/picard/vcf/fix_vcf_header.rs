//! Port of `picard/vcf/FixVcfHeader.java` (owner: T05).
// Copyright (c) 2016 Nils Homer. See licenses/picard-LICENSE.txt.

use super::vcf_format_converter::{CopyInput, VariantOutput, copy_records, open_variant_reader};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files, local_path};
use ruhtsjdk::htsjdk::{
    samtools::util::IOUtil,
    variant::{
        variantcontext::{
            Genotype,
            writer::{Options, VariantContextWriterBuilder},
        },
        vcf::{
            VCFFileReader, VCFFilterHeaderLine, VCFFormatHeaderLine, VCFHeader, VCFHeaderLineCount,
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
        let mut reader = if header.is_none()
            && !VCFFileReader::isBCF(&input)
            && (output.ends_with(".vcf") || output.ends_with(".vcf.gz"))
        {
            CopyInput::open_picard_copy(Path::new(&input), false)?
        } else {
            CopyInput::Parsed(open_variant_reader(&input, false)?)
        };
        let existing = reader.header();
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
        match &mut reader {
            CopyInput::Parsed(input) => copy_records(input, &mut writer)?,
            CopyInput::Text(input) => {
                let mut iterator = input.iterator()?;
                for record in iterator.by_ref() {
                    writer.add_site_record(record?)?;
                }
                iterator.close();
            }
        }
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

// Only the discovery pass uses this shortcut. A complete GT-only text
// column with these allele indices is valid for a biallelic record and
// cannot contribute extended FORMAT keys. Everything else must go through
// the lazy parser, including malformed calls and noncanonical encodings.
fn plain_gt_columns(text: &str, samples: i32) -> bool {
    let Some(fields) = text.as_bytes().strip_prefix(b"GT") else {
        return false;
    };
    let (calls, tail) = fields.as_chunks::<4>();
    samples > 0
        && tail.is_empty()
        && calls.len() == samples as usize
        && calls
            .iter()
            .all(|c| matches!(c, [b'\t', b'0' | b'1', b'/' | b'|', b'0' | b'1']))
}

// Discovery needs only extended FORMAT keys. These five standard
// fields cannot provide one. Accept only fully checked, nonnegative
// decimal fields that fit i32, and let the original parser handle
// all other representations, including malformed or extra columns.
fn standard_columns(text: &str, samples: i32) -> bool {
    fn number(s: &[u8]) -> bool {
        (1..=9).contains(&s.len()) && s.iter().all(u8::is_ascii_digit)
    }
    fn numbers(s: &[u8], count: usize) -> bool {
        let mut values = s.split(|&b| b == b',');
        (0..count).all(|_| values.next().is_some_and(number)) && values.next().is_none()
    }
    fn sample(s: &[u8]) -> bool {
        if s == b"./." {
            return true;
        }
        let [b'0' | b'1', b'/' | b'|', b'0' | b'1', b':', rest @ ..] = s else {
            return false;
        };
        let mut fields = rest.split(|&b| b == b':');
        fields.next().is_some_and(|x| numbers(x, 2))
            && fields.next().is_some_and(number)
            && fields.next().is_some_and(number)
            && fields.next().is_some_and(|x| numbers(x, 3))
            && fields.next().is_none()
    }
    let Some(raw) = text.as_bytes().strip_prefix(b"GT:AD:DP:GQ:PL\t") else {
        return false;
    };
    let mut columns = raw.split(|&b| b == b'\t');
    samples > 0
        && (0..samples).all(|_| columns.next().is_some_and(sample))
        && columns.next().is_none()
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
            let calls = record.getGenotypes();
            if !(record.isBiallelic()
                && calls
                    .getUnparsedGenotypeData::<String>()
                    .is_some_and(|raw| {
                        let count = existing.getNGenotypeSamples();
                        plain_gt_columns(&raw, count) || standard_columns(&raw, count)
                    }))
            {
                for genotype in calls.iterator()? {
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

#[cfg(test)]
mod tests {
    use super::{plain_gt_columns, standard_columns};

    #[test]
    fn standard_columns_require_bounded_values_and_exact_counts() {
        let base = "GT:AD:DP:GQ:PL\t";
        for v in ["./.", "1|0:20,9:42:1:3,0,18", "0/1:0,1:999999999:0:9,8,7"] {
            let row = format!("{base}{v}\t./.");
            assert!(standard_columns(&row, 2));
            assert!(!standard_columns(&row, 1));
            assert!(!standard_columns(&row, 3));
            assert!(!standard_columns(&row.replace("PL", "ZZ"), 2));
        }
        let valid = "0/1:2,3:5:8:33,0,12";
        for (i, &b) in valid.as_bytes().iter().enumerate() {
            for ch in 0..=127 {
                let mut sample = valid.as_bytes().to_vec();
                sample[i] = ch;
                let allowed = match i {
                    0 | 2 => matches!(ch, b'0' | b'1'),
                    1 => matches!(ch, b'/' | b'|'),
                    _ if b.is_ascii_digit() => ch.is_ascii_digit(),
                    _ => b == ch,
                };
                assert_eq!(
                    standard_columns(
                        &format!("{base}{}", std::str::from_utf8(&sample).unwrap()),
                        1
                    ),
                    allowed
                );
            }
        }
        for v in [
            "",
            ".",
            "0/2",
            "0/0:1,2:3:4:5,6,7:",
            "0/0:1,2:2147483648:4:5,6,7",
            "0/0:1,2:3:4.1:5,6,7",
            "0/0:1,2:3:4:5,6",
            "0/0:1:3:4:5,6,7",
            "0/0:1,2:3:4:5,6,7,8",
        ] {
            assert!(!standard_columns(&format!("{base}{v}"), 1));
        }
    }

    #[test]
    fn only_complete_biallelic_gt_text_can_skip_materialization() {
        for left in ['0', '1'] {
            for right in ['0', '1'] {
                for sep in ['|', '/'] {
                    let text = format!("GT\t{left}{sep}{right}\t0/1");
                    assert!(plain_gt_columns(&text, 2));
                    assert!(!plain_gt_columns(&text, 1));
                    assert!(!plain_gt_columns(&text, 3));
                    for (at, old) in text.bytes().enumerate() {
                        for byte in 0..=127 {
                            let mut copy = text.as_bytes().to_vec();
                            copy[at] = byte;
                            let valid = match old {
                                b'0' | b'1' => matches!(byte, b'0' | b'1'),
                                b'/' | b'|' => matches!(byte, b'/' | b'|'),
                                _ => old == byte,
                            };
                            assert_eq!(
                                plain_gt_columns(std::str::from_utf8(&copy).unwrap(), 2),
                                valid
                            );
                        }
                    }
                }
            }
        }
        for text in [
            "GT",
            "GT\t.",
            "GT\t0/1:",
            "GT:ZZ\t0/1:x",
            "GT\t1/2",
            "GT\t./.",
            "GT\t0/1\t",
            "GT\t0/1/1",
        ] {
            assert!(!plain_gt_columns(text, 1));
        }
        assert!(!plain_gt_columns("GT", 0));
    }
}
