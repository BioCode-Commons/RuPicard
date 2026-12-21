//! Port of picard/vcf/VcfFormatConverter.java (owner: T05).

use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::{
    samtools::Defaults,
    variant::{
        variantcontext::{
            VariantContext,
            writer::{Options, VariantContextWriter, VariantContextWriterBuilder},
        },
        vcf::{VCFFileReader, VCFHeader, VCFReader},
    },
};
use std::{fs::File, io, path::Path};

pub struct VcfFormatConverter {
    pub create_index: bool,
}

impl Default for VcfFormatConverter {
    fn default() -> Self {
        Self::new()
    }
}

#[allow(non_snake_case)]
impl VcfFormatConverter {
    pub fn new() -> Self {
        Self { create_index: true }
    }

    pub fn doWork(&self, input: &str, output: &str, require_index: bool) -> NativeResult<i32> {
        check_files(&[input], Some(output))?;
        let mut reader = open_variant_reader(input, require_index)?;
        // VCFHeader's copy constructor rebuilds the metadata and sample indexes.
        let header = VCFHeader::copy(reader.getFileHeader());
        let dictionary = header.getSequenceDictionary()?;
        if self.create_index && dictionary.is_none() {
            return Err("picard.PicardException: A sequence dictionary must be available in the input file when creating indexed output.".into());
        }
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setOutputFile(output)?
            .setReferenceDictionary(dictionary)
            .modifyOption(Options::INDEX_ON_THE_FLY, self.create_index);
        let mut writer = VariantOutput::build(&mut builder, output)?;
        writer.writeHeader(&header)?;
        copy_records(&mut reader, &mut writer)?;
        reader.close()?;
        writer.close()?;
        Ok(0)
    }
}

/// Forward each context without forcing lazy genotypes to decode.
pub(super) fn copy_records(
    reader: &mut VCFFileReader,
    writer: &mut VariantOutput,
) -> NativeResult<()> {
    let mut iterator = reader.iterator()?;
    for record in iterator.by_ref() {
        writer.add(record?)?;
    }
    iterator.close();
    Ok(())
}

/// Picard closes these writers only after successful iteration. On an early
/// return an unclosed Java BufferedOutputStream discards its pending bytes,
/// while dropping Rust's BufWriter flushes them. Keep a handle to the new
/// output so a failed conversion can retain exactly the already written prefix.
pub(super) struct VariantOutput {
    writer: Option<Box<dyn VariantContextWriter>>,
    file: Option<File>,
}

#[allow(non_snake_case)]
impl VariantOutput {
    pub(super) fn build(
        builder: &mut VariantContextWriterBuilder,
        output: &str,
    ) -> NativeResult<Self> {
        let writer = builder.build()?;
        let path = Path::new(output);
        // Open only an existing regular file, without truncating or creating it.
        let file = if path.is_file() {
            File::options().write(true).open(path).ok()
        } else {
            None
        };
        Ok(Self {
            writer: Some(writer),
            file,
        })
    }

    pub(super) fn writeHeader(&mut self, header: &VCFHeader) -> io::Result<()> {
        self.writer
            .as_mut()
            .expect("open writer")
            .writeHeader(header)
    }

    pub(super) fn add(&mut self, record: VariantContext) -> io::Result<()> {
        self.writer.as_mut().expect("open writer").add(record)
    }

    pub(super) fn close(mut self) -> io::Result<()> {
        // An index error can occur after the data file was closed. Preserve
        // the finished file in that case as well.
        self.writer.take().expect("open writer").close()
    }
}

impl Drop for VariantOutput {
    fn drop(&mut self) {
        let (Some(writer), Some(file)) = (self.writer.take(), self.file.as_ref()) else {
            return;
        };
        let Ok(before) = file.metadata() else { return };
        drop(writer);
        if let Ok(after) = file.metadata()
            && after.len() > before.len()
            && after.len() - before.len() <= Defaults::BUFFER_SIZE as u64
        {
            let _ = file.set_len(before.len());
        }
    }
}

/// A non-tabix Tribble reader uses an InputStreamReader over a
/// PositionalBufferedStream. Each decoder refill requests 8192 bytes, even
/// across gzip members. Rust Read may return after one member. Match the
/// header refills before opening an output, including trailer failures.
pub(super) fn check_compressed_header(path: &Path) -> NativeResult<()> {
    use ruhtsjdk::htsjdk::{samtools::util::IOUtil, tribble::AbstractFeatureReader};
    use std::io::Read;

    if !AbstractFeatureReader::hasBlockCompressedFileExtension(path)
        || !path.is_file()
        || AbstractFeatureReader::isTabix(&path.to_string_lossy(), None)?
    {
        return Ok(());
    }

    let mut stream = IOUtil::openGzipFileForReading(path)?;
    let mut block = [0_u8; 8192];
    let mut prefix = 0;
    loop {
        let mut used = 0;
        while used < block.len() {
            match stream.read(&mut block[used..]) {
                Ok(0) => return Ok(()),
                Ok(n) => used += n,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => {
                    return Err(format!(
                        "Unable to parse header with error: {e}, for input source: {}",
                        path.display()
                    )
                    .into());
                }
            }
        }
        for byte in block {
            if matches!(byte, b'\n' | b'\r') {
                if prefix == 6 {
                    return Ok(());
                }
                prefix = 0;
            } else if prefix < 6 {
                prefix = if b"#CHROM"[prefix] == byte {
                    prefix + 1
                } else {
                    7
                };
            }
        }
    }
}

pub(super) fn open_variant_reader(
    path: impl AsRef<Path>,
    require_index: bool,
) -> NativeResult<VCFFileReader> {
    let path = path.as_ref();
    let reader = VCFFileReader::withRequirement(path, require_index)?;
    check_compressed_header(path)?;
    Ok(reader)
}
