//! Port of `picard/vcf/SplitVcfs.java` (owner: T05).

use super::make_sites_only_vcf::missing_dictionary;
use crate::helpers::lifecycle;
use crate::helpers::progress::position_logger;
use crate::helpers::{arguments::Late, exceptions};
use crate::picard::cmdline::command_line_program::{
    NativeResult, OutputFiles, check_files, local_path, refuse_input,
};
use ruhtsjdk::htsjdk::{
    samtools::{SamReaderFactory, util::IOUtil},
    variant::{
        variantcontext::writer::{Options, VariantContextWriter, VariantContextWriterBuilder},
        vcf::VCFReader,
    },
};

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

    /// `indel` fails if the argument is null, but only after the SNP file exists, and `strict` only
    /// at a variant that is neither a SNP nor an indel.
    pub fn doWork(
        &self,
        input: &str,
        snp: &str,
        indel: NativeResult<&str>,
        dict: Option<&str>,
        strict: Late<bool>,
    ) -> NativeResult<i32> {
        let path = local_path(input)?;
        let input = path.to_str().ok_or("Non-UTF8 file name")?;
        check_files(&[input], None)?;
        let mut reader = super::vcf_format_converter::open_variant_reader(&path, false)?;
        let header = reader.getFileHeader();
        // An explicit dictionary is read even when indexing is disabled.
        // It is used by the writers without replacing either output header.
        let dictionary = if let Some(dict) = dict {
            let reference = self
                .reference_sequence
                .as_deref()
                .map(local_path)
                .transpose()?;
            let sam_header = SamReaderFactory::makeDefault()
                .referenceSequenceNullable(
                    crate::helpers::hts_records::absolute_reference(reference.as_deref())?
                        .as_deref(),
                )?
                .getFileHeaderPath(IOUtil::absolutePath(local_path(dict)?)?)?;
            Some(sam_header.getSequenceDictionary().clone())
        } else {
            header.getSequenceDictionary()?
        };
        if self.create_index && dictionary.is_none() {
            return Err(missing_dictionary().into());
        }

        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setReferenceDictionary(dictionary)
            .clearOptions()
            .modifyOption(Options::INDEX_ON_THE_FLY, self.create_index);
        if let Ok(indel) = indel {
            refuse_input([input], indel)?;
        }
        refuse_input([input], snp)?;
        let mut files = OutputFiles::default();
        files.add(snp);
        builder.setOutputFile(snp)?;
        let mut snp_writer = builder.build()?;
        let indel = indel?;
        refuse_input([input], indel)?;
        files.add(indel);
        // See KNOWN-CONDITIONS: the index creator of a compressed SNP file is not for the indels.
        builder.clearIndexCreator();
        builder.setOutputFile(indel)?;
        let mut indel_writer = builder.build()?;
        snp_writer.writeHeader(header)?;
        indel_writer.writeHeader(header)?;

        {
            let mut iterator = reader.streamingIterator()?;
            let mut progress = position_logger("SplitVcfs", 10_000, "Processed", "records");
            let mut incorrect = 0i32;
            for record in iterator.by_ref() {
                let context = record?;
                let place = progress.place(&context);
                let writer = if context.isIndel() {
                    Some(&mut indel_writer)
                } else if context.isSNP() {
                    Some(&mut snp_writer)
                } else {
                    None
                };
                if let Some(writer) = writer {
                    writer.add(context)?;
                    if files.is_shared() {
                        writer.settle()?;
                    }
                } else if strict.clone()? {
                    return Err(exceptions::error(
                        "java.lang.IllegalStateException",
                        format!("Found a record with type {}", context.getType().name()),
                    )
                    .into());
                } else {
                    incorrect = incorrect.wrapping_add(1);
                }
                place.record();
            }
            if incorrect > 0 {
                lifecycle::log("SplitVcfs").debugLazy(|| {
                    format!("Found {incorrect} records that didn't match SNP or INDEL")
                });
            }
            iterator.close();
        }
        reader.close()?;
        snp_writer.close()?;
        indel_writer.close()?;
        Ok(0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::samtools::{Defaults, util::BlockCompressedOutputStream};
    use std::{
        fs::{self, File},
        io::{BufWriter, Write},
    };

    /// Both writers fill more blocks than it takes to use the pool. All indels come before the
    /// SNPs, which are more. The buffer behind the compression holds five blocks, and the indels
    /// fill eleven. If the last one waited for a thread, the five before it would replace SNPs.
    #[test]
    fn outputs_with_one_file_leave_the_bytes_of_a_single_thread() {
        let name = format!("rupicard-split-vcfs-{}", std::process::id());
        let directory = std::env::temp_dir().join(name);
        fs::create_dir_all(&directory).unwrap();
        let path = |name: &str| directory.join(name).to_str().unwrap().to_owned();
        let mut text = "##fileformat=VCFv4.2\n##contig=<ID=c,length=99999999>\n".to_owned();
        text += "##INFO=<ID=X,Number=1,Type=String,Description=\"x\">\n";
        text += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let mut state = 1u64;
        for i in 1..45_000 {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(9);
            let reference = if i < 14_000 { "AT" } else { "A" };
            let info = format!("{state:016x}{:016x}", state.rotate_left(29));
            text += &format!("c\t{i}\t.\t{reference}\tG\t.\t.\tX={info}\n");
        }
        let input = path("in.vcf");
        fs::write(&input, text).unwrap();
        let run = |snp: &str, indel: &str| {
            let split = SplitVcfs {
                create_index: false,
                ..SplitVcfs::new()
            };
            let status = split.doWork(&input, snp, Ok(indel), None, Ok(true));
            assert_eq!(status.unwrap(), 0);
        };
        let texts = [path("snp.vcf"), path("indel.vcf")];
        run(&texts[0], &texts[1]);
        // Without a name, the streams do not use the pool.
        let expected = path("expected");
        let mut streams = [0, 1].map(|_| {
            let file = File::create(&expected).unwrap();
            let file = BufWriter::with_capacity(Defaults::BUFFER_SIZE as usize, file);
            BlockCompressedOutputStream::new(file, None).unwrap()
        });
        for (stream, text) in streams.iter_mut().zip(&texts).rev() {
            stream.write_all(&fs::read(text).unwrap()).unwrap();
        }
        streams
            .iter_mut()
            .for_each(|stream| stream.close().unwrap());
        // Another spelling of the same name
        run(&path("both.vcf.gz"), &path("./both.vcf.gz"));
        assert!(fs::read(path("both.vcf.gz")).unwrap() == fs::read(&expected).unwrap());
        fs::remove_dir_all(&directory).unwrap();
    }

    /// Picard builds both writers with one builder, which keeps the index creator of a compressed
    /// SNP file for the indels, and fails. Here each file has its own index.
    #[test]
    fn each_output_has_its_own_index() {
        let name = format!("rupicard-split-index-{}", std::process::id());
        let directory = std::env::temp_dir().join(name);
        fs::create_dir_all(&directory).unwrap();
        let path = |name: &str| directory.join(name).to_str().unwrap().to_owned();
        let header = "##fileformat=VCFv4.2\n##contig=<ID=c,length=99>\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let run = |record: &str, snp: &str, indel: &str, create_index: bool| {
            fs::write(path("in.vcf"), format!("{header}{record}")).unwrap();
            let split = SplitVcfs {
                create_index,
                ..SplitVcfs::new()
            };
            let (snp, indel) = (path(snp), path(indel));
            let status = split.doWork(&path("in.vcf"), &snp, Ok(&indel), None, Ok(true));
            status.map_err(|e| e.to_string())
        };
        let insertion = "c\t5\t.\tA\tAT\t.\t.\t.\n";
        assert_eq!(run(insertion, "s.vcf.gz", "i.vcf", true), Ok(0));
        assert!(fs::metadata(path("i.vcf.idx")).is_ok());
        assert!(fs::metadata(path("i.vcf.tbi")).is_err());
        assert_eq!(run(insertion, "s.vcf.gz", "i.vcf", false), Ok(0));
        assert_eq!(run(insertion, "s.vcf.gz", "i.vcf.gz", true), Ok(0));
        assert_eq!(run(insertion, "s.vcf", "i.vcf.gz", true), Ok(0));
        assert_eq!(run("", "s.vcf.gz", "i.bcf", true), Ok(0));
        assert!(fs::metadata(path("i.bcf.idx")).is_ok());
        fs::remove_dir_all(&directory).unwrap();
    }
}
