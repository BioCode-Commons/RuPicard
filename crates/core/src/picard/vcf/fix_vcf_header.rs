//! Port of `picard/vcf/FixVcfHeader.java` (owner: T05).
// Copyright (c) 2016 Nils Homer. See licenses/picard-LICENSE.txt.

use super::{
    vcf_format_converter::{copy_records, open_variant_reader},
    vcf_utils::PlainCalls,
};
use crate::helpers::progress::position_logger;
use crate::helpers::{exceptions, lifecycle};
use crate::picard::cmdline::command_line_program::{
    NativeResult, local_path, refuse_input, warn_if_replaced,
};
use ruhtsjdk::htsjdk::{
    samtools::util::{IOUtil, Log, LogLevel},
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
use rupicard_jdk::java::util::{hash_map::JavaKey, hash_set::JavaHashSet};
use std::{collections::BTreeMap, path::Path};

#[derive(Default)]
pub struct FixVcfHeader;

#[allow(non_snake_case)]
impl FixVcfHeader {
    pub fn customCommandLineValidation(
        header: Option<&str>,
        check_first: i32,
    ) -> Option<Vec<String>> {
        (header.is_some() && check_first >= 0).then(|| {
            vec!["CHECK_FIRST_N_RECORDS should no be specified when HEADER is specified".into()]
        })
    }

    pub fn doWork(
        input: &str,
        output: &str,
        header: Option<&str>,
        check_first: i32,
        enforce: bool,
    ) -> NativeResult<i32> {
        let input = local_path(input)?;
        IOUtil::assertFileIsReadable(&input)?;
        let header = header.map(local_path).transpose()?;
        if let Some(path) = &header {
            IOUtil::assertFileIsReadable(path)?;
        }

        // The original reader remains untouched until the output pass.
        let mut reader = open_variant_reader(&input, false)?;
        let existing = reader.getFileHeader();
        let log = lifecycle::log("FixVcfHeader");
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
            if Log::isEnabled(LogLevel::INFO) {
                for line in out.getFilterLines() {
                    let id = line.getID();
                    if !existing.hasFilterLine(id) {
                        log.info(["FILTER line found in HEADER will be added to OUTPUT: ", id]);
                    }
                }
                for line in out.getInfoHeaderLines() {
                    let id = line.getID();
                    if !existing.hasInfoLine(id) {
                        log.info(["INFO line found in HEADER will be added to OUTPUT: ", id]);
                    }
                }
                for line in out.getFormatHeaderLines() {
                    let id = line.getID();
                    // Picard also checks INFO for FORMAT lines here.
                    if !existing.hasInfoLine(id) {
                        log.info(["FORMAT line found in HEADER will be added to OUTPUT: ", id]);
                    }
                }
            }
            out
        } else {
            let out = discover(&input, existing, check_first)?;
            log.info(["VCF header re-built."]);
            out
        };

        // Delay the output check until discovery and sample validation have
        // succeeded. Protect the input files if OUTPUT names an existing alias.
        if Path::new(output).exists() {
            refuse_input([&input], output)?;
            if let Some(header) = &header {
                warn_if_replaced([header], output);
            }
        }
        // FixVcfHeader forces indexing and strict validation even when the
        // general Picard options specify CREATE_INDEX=false or LENIENT.
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setOption(Options::INDEX_ON_THE_FLY)
            .setOutputFile(output)?
            .unsetOption(Options::ALLOW_MISSING_FIELDS_IN_HEADER)
            .setReferenceDictionary(out_header.getSequenceDictionary()?);
        let mut writer = builder.build()?;
        writer.writeHeader(&out_header)?;
        log.info(["Writing the output VCF."]);
        copy_records(
            &mut reader,
            &mut writer,
            output,
            position_logger("FixVcfHeader", 1_000_000, "read", "records"),
        )?;
        writer.close()?;
        reader.close()?;
        Ok(0)
    }

    fn enforceSameSamples(existing: &VCFHeader, replacement: &VCFHeader) -> NativeResult<()> {
        // Picard compares the sorted lists, regardless of the column order.
        let left = existing.getSampleNamesInOrder().unwrap_or_default();
        let right = replacement.getSampleNamesInOrder().unwrap_or_default();
        if left.len() != right.len() {
            return Err(exceptions::error(
                "picard.PicardException",
                "The input VCF had a different # of samples than the input VCF header.",
            )
            .into());
        }
        for (i, (a, b)) in left.iter().zip(right).enumerate() {
            if a != b {
                return Err(exceptions::error(
                    "picard.PicardException",
                    format!("Mismatch in the {i}th sample: '{a}' != '{b}'"),
                )
                .into());
            }
        }
        Ok(())
    }
}

/// The ids that are not known yet. `order` gives all ids in the order of Java's map. It is only made
/// if one of them is new.
fn unknown<'a>(
    mut ids: impl Iterator<Item = &'a str>,
    known: impl Fn(&str) -> bool,
    order: impl FnOnce() -> Vec<String>,
) -> Vec<String> {
    if ids.all(&known) {
        return Vec::new();
    }
    let mut ids = order();
    ids.retain(|id| !known(id));
    ids
}

// Equivalence: EQP-PLAIN-CALLS
fn discover(input: &Path, existing: &VCFHeader, check_first: i32) -> NativeResult<VCFHeader> {
    let mut filters = BTreeMap::new();
    let mut infos = BTreeMap::new();
    let mut formats = BTreeMap::new();
    let mut scan = open_variant_reader(input, false)?;
    let log = lifecycle::log("FixVcfHeader");
    log.info(["Reading in records to re-build the header."]);
    let mut progress = position_logger("FixVcfHeader", 1_000_000, "read", "records");
    {
        let mut records = scan.iterator()?;
        for (i, record) in records.by_ref().enumerate() {
            let record = record?;
            for id in record.filter_order() {
                if existing.hasFilterLine(id) || filters.contains_key(id) {
                    continue;
                }
                log.infoLazy(|| format!("Will add an FILTER line with id: {id}"));
                let line = VCFFilterHeaderLine::new(
                    id,
                    "Missing description: this FILTER line was added by Picard's FixVCFHeader",
                )?;
                filters.insert(id.clone(), line);
            }
            let known = |id: &str| existing.hasInfoLine(id) || infos.contains_key(id);
            for id in unknown(record.getAttributes().keys(), known, || {
                record.info_order().to_vec()
            }) {
                log.infoLazy(|| format!("Will add an INFO line with id: {id}"));
                let line = VCFInfoHeaderLine::new(
                    &id,
                    VCFHeaderLineCount::UNBOUNDED,
                    VCFHeaderLineType::String,
                    "Missing description: this INFO line was added by Picard's FixVCFHeader",
                )?;
                infos.insert(id, line);
            }
            // See EQP-PLAIN-CALLS
            let genotypes = match PlainCalls::of(&record) {
                Some(_) => &[][..],
                None => record.getGenotypes().getGenotypes()?,
            };
            for genotype in genotypes {
                let known = |id: &str| existing.hasFormatLine(id) || formats.contains_key(id);
                let attributes = genotype.getExtendedAttributes();
                for id in unknown(attributes.keys(), known, || genotype.attribute_order()) {
                    log.infoLazy(|| format!("Will add FORMAT line with id: {id}"));
                    let line = VCFFormatHeaderLine::new(
                        &id,
                        VCFHeaderLineCount::UNBOUNDED,
                        VCFHeaderLineType::String,
                        "Missing description: this FORMAT line was added by Picard's FixVCFHeader",
                    )?;
                    formats.insert(id, line);
                }
            }
            progress.recordPosition(Some(record.getContig()), record.getStart());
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

    // The order of the set is visible in the sequence dictionary stored in a
    // Tribble index. Contig hashes depend only on the VCF fields and index.
    let added = lines.split_off(original_count);
    let lines = in_hash_set_order(lines, added);
    Ok(VCFHeader::fromMetaDataAndSamples(
        lines,
        existing
            .getSampleNamesInOrder()
            .unwrap_or_default()
            .to_vec(),
    )?)
}

/// A header line in a set. HTSJDK's class implements the raw type `Comparable`, which `HashSet`
/// does not use.
struct HeaderLine(VCFMetadataLine);
impl JavaKey for HeaderLine {
    fn hash_code(&self) -> i32 {
        self.0.hashCode()
    }
    fn equals(&self, other: &Self) -> bool {
        self.0 == other.0
    }
}
/// The lines of `new HashSet<>(first)` after `addAll(more)`, in its iteration order.
pub(super) fn in_hash_set_order(
    first: Vec<VCFMetadataLine>,
    more: Vec<VCFMetadataLine>,
) -> Vec<VCFMetadataLine> {
    let mut set = JavaHashSet::from_elements(first.into_iter().map(HeaderLine));
    set.add_all(more.into_iter().map(HeaderLine));
    set.into_iter().map(|line| line.0).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn new_ids_have_the_given_order() {
        let order = || Vec::from(["C", "B", "A"].map(str::to_owned));
        let ids = || ["A", "B", "C"].into_iter();
        assert_eq!(unknown(ids(), |id| id == "B", order), ["C", "A"]);
        let order = || panic!("nothing to order");
        assert!(unknown(ids(), |_| true, order).is_empty());
    }

    /// The FORMAT keys that a pass over `rows` adds to a header without any, or its error
    fn added_formats(name: &str, samples: usize, rows: &str) -> Result<Vec<String>, String> {
        let file = std::env::temp_dir().join(format!("formats-{}-{name}.vcf", std::process::id()));
        let header = "##fileformat=VCFv4.2\n##contig=<ID=c,length=9999>\n";
        let columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
        let names: String = (0..samples).map(|i| format!("\ts{i}")).collect();
        std::fs::write(&file, format!("{header}{columns}{names}\n{rows}")).unwrap();
        let reader = open_variant_reader(&file, false).unwrap();
        let found = discover(&file, reader.getFileHeader(), -1);
        std::fs::remove_file(&file).unwrap();
        let found = found.map_err(|e| e.to_string())?;
        let ids = found.getFormatHeaderLines();
        let mut ids: Vec<_> = ids.iter().map(|line| line.getID().to_owned()).collect();
        for key in Genotype::PRIMARY_KEYS {
            assert!(ids.iter().any(|id| id == key), "{key}");
        }
        ids.retain(|id| !Genotype::PRIMARY_KEYS.contains(&id.as_str()));
        Ok(ids)
    }

    fn row(position: usize, genotypes: &str) -> String {
        format!("c\t{position}\t.\tA\tC\t.\tPASS\t.\t{genotypes}\n")
    }

    /// Genotypes with standard keys, damaged ones among them, with the answer of Picard
    #[test]
    fn genotypes_add_their_keys_or_fail_as_in_picard() {
        let too_few = |found: usize, samples: usize| {
            format!(
                "there are {found} genotypes while the header requires that {samples} genotypes \
                 be present for all records at c:1"
            )
        };
        let too_many = "There are too many keys for the sample s0";
        let no_allele = "The allele with index 2 is not defined in the REF/ALT columns";
        let standard = "GT:AD:DP:GQ:PL\t";
        let check = |samples: usize, genotypes: &str, expected: Result<&[&str], &str>| {
            let found = added_formats("rows", samples, &row(1, genotypes));
            match (&found, expected) {
                (Err(found), Err(text)) => assert!(found.contains(text), "{genotypes:?}: {found}"),
                (Ok(found), Ok(ids)) => assert_eq!(found, ids, "{genotypes:?}"),
                _ => panic!("{genotypes:?}: {found:?}"),
            }
        };
        for (genotypes, expected) in [
            ("GT", Err(&*too_few(0, 1))),
            ("GT\t.", Ok(&[][..])),
            ("GT\t0/1:", Err(too_many)),
            ("GT:ZZ\t0/1:x", Ok(&["ZZ"])),
            ("GT\t1/2", Err(no_allele)),
            ("GT\t./.", Ok(&[])),
            ("GT\t0/1\t", Ok(&[])),
            ("GT\t0/1/1", Ok(&[])),
        ] {
            check(1, genotypes, expected);
        }
        for (sample, expected) in [
            ("", Ok(&[][..])),
            (".", Ok(&[])),
            ("0/2", Err(no_allele)),
            ("0/0:1,2:3:4:5,6,7:", Err(too_many)),
            ("0/0:1,2:2147483648:4:5,6,7", Err("\"2147483648\"")),
            ("0/0:1,2:3:4.1:5,6,7", Ok(&[])),
            ("0/0:1,2:3:4:5,6", Ok(&[])),
            ("0/0:1:3:4:5,6,7", Ok(&[])),
            ("0/0:1,2:3:4:5,6,7,8", Ok(&[])),
        ] {
            check(1, &format!("{standard}{sample}"), expected);
        }
        for (sample, unknown) in [
            ("./.", &[][..]),
            ("1|0:20,9:42:1:3,0,18", &["ZZ"]),
            ("0/1:0,1:999999999:0:9,8,7", &["ZZ"]),
        ] {
            let genotypes = format!("{standard}{sample}\t./.");
            check(2, &genotypes, Ok(&[]));
            check(1, &genotypes, Ok(&[]));
            check(3, &genotypes, Err(&too_few(2, 3)));
            // A key without a value adds nothing.
            check(2, &genotypes.replace("PL", "ZZ"), Ok(unknown));
        }
    }

    /// All biallelic calls, and every digit at every place of a sample with the standard keys
    #[test]
    fn standard_genotypes_add_no_key() {
        let mut rows = String::new();
        let mut count = 0;
        let mut add = |genotypes: &str| {
            count += 1;
            rows += &row(count, genotypes);
        };
        for (left, right) in [('0', '0'), ('0', '1'), ('1', '0'), ('1', '1')] {
            for separator in ['|', '/'] {
                add(&format!("GT\t{left}{separator}{right}\t0/1"));
            }
        }
        let valid = "0/1:2,3:5:8:33,0,12";
        for (at, old) in valid.char_indices() {
            let others = match at {
                0 | 2 => "01",
                1 => "/|",
                _ if old.is_ascii_digit() => "0123456789",
                _ => continue,
            };
            for new in others.chars() {
                let (before, after) = (&valid[..at], &valid[at + 1..]);
                add(&format!("GT:AD:DP:GQ:PL\t{before}{new}{after}\t./."));
            }
        }
        assert_eq!(count, 8 + 6 + 90);
        assert_eq!(added_formats("digits", 2, &rows), Ok(Vec::new()));
        rows += &row(count + 1, "GT:YY\t0/1\t0/1:3");
        assert_eq!(added_formats("digits", 2, &rows), Ok(vec!["YY".to_owned()]));
    }
}
