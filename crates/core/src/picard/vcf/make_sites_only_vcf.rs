//! Port of `picard/vcf/MakeSitesOnlyVcf.java` (owner: T05).

use super::vcf_format_converter::open_variant_reader;
use crate::helpers::exceptions;
use crate::helpers::progress::{PositionLogger, position_logger};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::samtools::util::Locatable;
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{
        VariantContext, VariantContextBuilder,
        writer::{Options, VariantContextWriter, VariantContextWriterBuilder},
    },
    vcf::{VCFFileReader, VCFHeader, VCFReader, VCFSiteRecord},
};
use rupicard_jdk::java::lang::throwable::JavaException;
use std::path::Path;

pub(super) fn missing_dictionary() -> JavaException {
    exceptions::error(
        "picard.PicardException",
        "A sequence dictionary must be available (either through the input file or by setting it explicitly) when creating indexed output.",
    )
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
        // Without samples most records can stay text (EQH-VCF-COPY). One thread makes them.
        let as_text = samples.is_empty()
            && !VCFFileReader::isBCF(input)
            && !VCFFileReader::decodesTextAhead(input);
        let mut text = None;
        let mut records = None;
        let header = if as_text {
            let sites = text.insert(VCFFileReader::openProjectedSites(Path::new(input), false)?);
            sites.getHeader().expect("checked by the reader").as_ref()
        } else {
            records
                .insert(open_variant_reader(input, false)?)
                .getFileHeader()
        };
        let metadata = VCFHeader::fromMetaData(header.getMetaDataInInputOrder());
        let dictionary = metadata.getSequenceDictionary()?;
        if self.create_index && dictionary.is_none() {
            return Err(missing_dictionary().into());
        }

        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setOutputFile(output)?
            .setReferenceDictionary(dictionary)
            .modifyOption(Options::INDEX_ON_THE_FLY, self.create_index);
        let mut writer = builder.build()?;

        // Picard receives a TreeSet, including requested samples absent from the input.
        samples.sort_unstable_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
        samples.dedup();
        let header = VCFHeader::fromMetaDataAndSamples(
            metadata.getMetaDataInInputOrder(),
            samples.iter().map(|s| (*s).to_owned()).collect(),
        )?;
        writer.writeHeader(&header)?;
        let mut progress = position_logger("MakeSitesOnlyVcf", 10_000, "Processed", "records");
        let add = |record: &VariantContext,
                   writer: &mut dyn VariantContextWriter,
                   progress: &mut PositionLogger| {
            let site = Self::subsetToSamplesWithOriginalAnnotations(record, &samples)?;
            let place = progress.place(&site);
            writer.add(site)?;
            place.record();
            NativeResult::Ok(())
        };
        if let Some(mut reader) = records {
            let mut iterator = reader.streamingIterator()?;
            for record in iterator.by_ref() {
                add(&record?, &mut *writer, &mut progress)?;
            }
            iterator.close();
            drop(iterator);
            reader.close()?;
        }
        if let Some(mut reader) = text {
            let mut iterator = reader.iterator()?;
            for site in iterator.by_ref() {
                match site? {
                    VCFSiteRecord::Plain(site) if writer.tryWritePlainSite(&site)? => {
                        progress.recordPosition(site.getContig(), site.getStart());
                    }
                    VCFSiteRecord::Plain(site) => {
                        add(&site.materialize()?, &mut *writer, &mut progress)?
                    }
                    VCFSiteRecord::Parsed(record) => add(&record, &mut *writer, &mut progress)?,
                }
            }
            iterator.close();
            drop(iterator);
            reader.close()?;
        }
        writer.close()?;
        Ok(0)
    }

    // Equivalence: EQP-VCF-SITE-ALLELES
    fn subsetToSamplesWithOriginalAnnotations(
        context: &VariantContext,
        samples: &[&str],
    ) -> NativeResult<VariantContext> {
        // Preserve every original allele and INFO annotation, including AN, AC and AF.
        let mut builder = VariantContextBuilder::fromVariant(context);
        let kept = context
            .getGenotypes()
            .subsetToSamples(samples.iter().copied())?;
        // fromVariant already retained every allele. Resetting the same
        // list only adds the builder's no-call check. Keep that check on
        // malformed sites (see EQP-VCF-SITE-ALLELES).
        if context.getAlleles().iter().any(|a| a.isNoCall()) {
            builder.alleles(context.getAlleles().to_vec());
        }
        builder.genotypes(kept);
        Ok(builder.makeOwned()?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::variant::{
        variantcontext::VariantAttribute,
        vcf::{VCFEncoder, VCFFileReader},
    };
    use std::sync::Arc;

    /// SplitMix64
    struct Random(u64);
    impl Random {
        fn below(&mut self, n: usize) -> usize {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            ((z ^ (z >> 31)) % n as u64) as usize
        }
        fn pick<T: Copy>(&mut self, values: &[T]) -> T {
            values[self.below(values.len())]
        }

        /// A record whose END often is not the end of its reference allele
        fn line(&mut self, samples: usize) -> String {
            let reference = self.pick(&["A", "A", "AC", "ACG"]);
            let alternate = self.pick(&["C", "T,G", "<DEL>", ".", "*", "AT", "T,.", "<DEL>,C"]);
            let end = 5 + self.pick(&[0, 1, 2, reference.len() - 1, reference.len() - 1]);
            let info = match self.below(40) {
                0..15 => ".".to_owned(),
                15..20 => format!("END={end}"),
                20..25 => format!("ZZ=1;END={end};AN=9;AC=1,2"),
                25 => "END=x;DB".to_owned(),
                26..32 => "AF=0.5,.;DB;AN=2".to_owned(),
                _ => "b=;a=%3B,1;DP=7".to_owned(),
            };
            let filter = self.pick(&[".", "PASS", "q1", "q1;q2"]);
            let id = self.pick(&[".", "rs1;rs2"]);
            let quality = self.pick(&[".", "0", "12.345"]);
            let mut line =
                format!("c\t5\t{id}\t{reference}\t{alternate}\t{quality}\t{filter}\t{info}");
            if samples > 0 {
                // With the second one the genotypes cannot be decoded.
                line += if self.below(20) > 0 {
                    "\tGT:DP"
                } else {
                    "\tDP"
                };
            }
            let alleles = alternate.split(',').filter(|&name| name != ".").count() + 1;
            for _ in 0..samples {
                let allele = |i: usize| {
                    if i < alleles {
                        i.to_string()
                    } else {
                        ".".into()
                    }
                };
                let [a, b] = [0; 2].map(|_| allele(self.below(alleles + 1)));
                let calls = [format!("{a}/{b}"), format!("{b}|{a}"), a];
                let call = &calls[self.below(3)];
                line += &format!("\t{call}:{}", self.pick(&[".", "3", "44"]));
            }
            line + "\n"
        }
    }

    /// `MakeSitesOnlyVcf.subsetToSamplesWithOriginalAnnotations` of Picard
    fn plain(context: &VariantContext, samples: &[&str]) -> NativeResult<VariantContext> {
        let mut builder = VariantContextBuilder::fromVariant(context);
        let kept = context.getGenotypes().subsetToSamples(samples)?;
        builder.alleles(context.getAlleles().to_vec());
        Ok(builder.genotypes(kept).make()?)
    }

    /// A record whose end is not the one that END or the reference allele states. The readers
    /// check that, so none of them returns such a record. A copy without filters is not checked.
    fn with_wrong_end(record: &VariantContext) -> VariantContext {
        let length = record.getEnd() - record.getStart() + 1;
        let mut builder = VariantContextBuilder::fromVariant(record);
        if length == record.getReference().length() {
            let end = (record.getEnd() + 1).to_string();
            builder.attribute("END", VariantAttribute::String(end));
        } else {
            builder.rmAttribute("END");
        }
        builder.make().unwrap()
    }

    #[test]
    fn a_site_is_the_same_if_its_alleles_are_set_again() {
        let file = std::env::temp_dir().join(format!("sites-only-{}.vcf", std::process::id()));
        let mut header = "##fileformat=VCFv4.2\n##contig=<ID=c>\n".to_owned();
        for (kind, key, number) in [
            ("INFO", "END", "1"),
            ("INFO", "AN", "1"),
            ("INFO", "AC", "A"),
            ("INFO", "DP", "1"),
            ("FORMAT", "DP", "1"),
        ] {
            header +=
                &format!("##{kind}=<ID={key},Number={number},Type=Integer,Description=\"d\">\n");
        }
        header += "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"d\">\n";
        header += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
        let mut random = Random(1);
        let (mut records, mut wrong_end, mut kept_genotypes, mut damaged) = (0, 0, 0, 0);
        for round in 0..150 {
            let names = &["s0", "s1", "s2"][..random.below(4)];
            let columns: String = names.iter().map(|name| format!("\t{name}")).collect();
            let format = if names.is_empty() { "" } else { "\tFORMAT" };
            let mut text = format!("{header}{format}{columns}\n");
            text.extend((0..20).map(|_| random.line(names.len())));
            std::fs::write(&file, text).unwrap();
            let samples: Vec<_> = (0..random.below(4))
                .map(|_| random.pick(&["s0", "s1", "s2", "none"]))
                .collect();
            let mut reader = VCFFileReader::withRequirement(&file, false).unwrap();
            let header = Arc::new(reader.getFileHeader().clone());
            let encoder = VCFEncoder::new(header, true, false);
            // A record that cannot be read ends the command before.
            let Ok(rows) = reader.iterator() else {
                continue;
            };
            for mut record in rows.map_while(Result::ok) {
                let moved = !record.filtersWereApplied() && random.below(3) == 0;
                if moved {
                    record = with_wrong_end(&record);
                }
                let show = |result: NativeResult<VariantContext>| {
                    let site = result.map_err(|e| e.to_string())?;
                    let names: Vec<_> = site
                        .getAttributes()
                        .keys()
                        .map(ToString::to_string)
                        .collect();
                    let line = encoder.encode(&site).map_err(|e| e.to_string())?;
                    Ok::<_, String>((line, names, site.getEnd(), site.getNSamples()))
                };
                let found =
                    MakeSitesOnlyVcf::subsetToSamplesWithOriginalAnnotations(&record, &samples);
                let [found, expected] = [found, plain(&record, &samples)].map(show);
                assert_eq!(found, expected, "round {round}, {samples:?}");
                records += 1;
                match found {
                    Ok((.., count)) => kept_genotypes += usize::from(count > 0),
                    Err(text) if text.contains("too many keys") => damaged += 1,
                    Err(text) => {
                        assert!(moved, "{text}");
                        wrong_end += 1;
                    }
                }
            }
        }
        std::fs::remove_file(file).unwrap();
        let plain_sites = records - wrong_end - kept_genotypes - damaged;
        let counts = [plain_sites, wrong_end, kept_genotypes, damaged];
        assert!(counts.iter().all(|&n| n > 50), "{counts:?}");
    }
}
