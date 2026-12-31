//! Port of picard/vcf/VcfFormatConverter.java (owner: T05).

use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::{
    samtools::{Defaults, util::IOUtil},
    tribble::CloseableTribbleIterator,
    variant::{
        variantcontext::{
            VariantContext,
            writer::{Options, VariantContextWriter, VariantContextWriterBuilder},
        },
        vcf::{BCFCopyReader, VCFFileReader, VCFHeader, VCFReader, VCFSiteReader, VCFSiteRecord},
    },
};
use std::{fs::File, io, path::Path};

// Java's main prints the exception class as well as its message. Rust's
// io::Error displays only the latter, even when it still holds an HTSJDK
// exception. Preserve the typed error until the command boundary.
pub(super) fn command_failure(error: Box<dyn std::error::Error>) -> Box<dyn std::error::Error> {
    use ruhtsjdk::htsjdk::{
        samtools::util::{IOUtilError, MergingIteratorError, RuntimeIOException, SortingError},
        tribble::TribbleException,
        variant::vcf::{VCFEncoderError, VCFHeaderLineError, VCFUtilsError},
    };
    let io = error.downcast_ref::<io::Error>();
    let inner: &dyn std::error::Error = match io.and_then(io::Error::get_ref) {
        Some(cause) => cause,
        None => error.as_ref(),
    };
    let class = if let Some(e) = inner.downcast_ref::<IOUtilError>() {
        e.className()
    } else if let Some(e) = inner.downcast_ref::<RuntimeIOException>() {
        e.getClassName()
    } else if let Some(e) = inner.downcast_ref::<TribbleException>() {
        e.getClassName()
    } else if let Some(e) = inner.downcast_ref::<VCFEncoderError>() {
        e.className()
    } else if let Some(e) = inner.downcast_ref::<VCFHeaderLineError>() {
        e.className()
    } else if let Some(e) = inner.downcast_ref::<VCFUtilsError>() {
        e.className()
    } else if let Some(e) = inner.downcast_ref::<MergingIteratorError>() {
        e.className()
    } else if let Some(e) = inner.downcast_ref::<SortingError>() {
        e.className()
    } else if io.is_some_and(|e| e.kind() == io::ErrorKind::InvalidInput)
        && error
            .to_string()
            .starts_with("Cannot invoke \"htsjdk.samtools.SAMSequenceRecord.getSequenceLength()\"")
    {
        // The writer currently reports an absent contig as untyped InvalidInput.
        "java.lang.NullPointerException"
    } else {
        return error;
    };
    format!("{class}: {error}").into()
}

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
        enum Input {
            Ordinary(CopyInput),
            Binary(BCFCopyReader),
        }
        let reader = if VCFFileReader::isBCF(output)
            || (VCFFileReader::isBCF(input) && CopyInput::text_output(output))
        {
            let path = Path::new(input);
            let reader = BCFCopyReader::open(path, require_index)?;
            check_compressed_header(path)?;
            Input::Binary(reader)
        } else if output.ends_with(".vcf") || output.ends_with(".vcf.gz") {
            Input::Ordinary(CopyInput::open_picard_copy(
                Path::new(input),
                require_index,
            )?)
        } else {
            Input::Ordinary(CopyInput::open(
                Path::new(input),
                CopyInput::text_output(output),
                require_index,
            )?)
        };
        let source = match &reader {
            Input::Ordinary(input) => input.header(),
            Input::Binary(input) => input.getFileHeader(),
        };
        // VCFHeader's copy constructor rebuilds the metadata and sample indexes.
        let header = VCFHeader::copy(source);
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
        match reader {
            Input::Ordinary(mut reader) => {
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
                reader.close()?;
            }
            Input::Binary(reader) => writer
                .writer
                .as_mut()
                .expect("open writer")
                .copyBCF(reader)?,
        }
        writer.close()?;
        Ok(0)
    }
}

// Merge and gather inspect only the positions. Split additionally checks
// the allele lengths. The reader retains typed BCF payloads behind each
// validated text projection for any later header or writer mismatch.
pub(super) enum CopyInput {
    Parsed(VCFFileReader),
    Text(VCFSiteReader),
}

impl CopyInput {
    pub(super) fn text_output(path: &str) -> bool {
        path.ends_with(".vcf") || IOUtil::hasBlockCompressedExtensionPath(path)
    }

    pub(super) fn open_picard_copy(path: &Path, require_index: bool) -> NativeResult<Self> {
        let reader = VCFFileReader::openPicardCopySitesWithRequirement(path, require_index)?;
        check_compressed_header(path)?;
        Ok(Self::Text(reader))
    }

    pub(super) fn open(path: &Path, text: bool, require_index: bool) -> NativeResult<Self> {
        if !text {
            return open_variant_reader(path, require_index).map(Self::Parsed);
        }
        let reader = VCFFileReader::openCopySitesWithRequirement(path, require_index)?;
        check_compressed_header(path)?;
        Ok(Self::Text(reader))
    }

    pub(super) fn header(&self) -> &VCFHeader {
        match self {
            Self::Parsed(reader) => reader.getFileHeader(),
            Self::Text(reader) => reader.getHeader().expect("checked VCF header"),
        }
    }

    pub(super) fn iterator(&mut self) -> io::Result<CopyCursor<'_>> {
        match self {
            Self::Parsed(reader) => reader.iterator().map(CopyCursor::Parsed),
            Self::Text(reader) => reader.iterator().map(CopyCursor::Text),
        }
    }

    pub(super) fn close(&mut self) -> io::Result<()> {
        match self {
            Self::Parsed(reader) => reader.close(),
            Self::Text(reader) => reader.close(),
        }
    }
}

pub(super) enum CopyCursor<'a> {
    Parsed(Box<dyn CloseableTribbleIterator<VariantContext> + 'a>),
    Text(Box<dyn CloseableTribbleIterator<VCFSiteRecord> + 'a>),
}

impl Iterator for CopyCursor<'_> {
    type Item = io::Result<VCFSiteRecord>;

    fn next(&mut self) -> Option<Self::Item> {
        match self {
            Self::Parsed(cursor) => cursor.next().map(|item| item.map(VCFSiteRecord::parsed)),
            Self::Text(cursor) => cursor.next(),
        }
    }
}

impl CopyCursor<'_> {
    pub(super) fn has_next(&mut self) -> bool {
        match self {
            Self::Parsed(cursor) => cursor.hasNext(),
            Self::Text(cursor) => cursor.hasNext(),
        }
    }

    pub(super) fn close(&mut self) {
        match self {
            Self::Parsed(cursor) => cursor.close(),
            Self::Text(cursor) => cursor.close(),
        }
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

    pub(super) fn try_write_ordered_run(
        &mut self,
        header: &VCFHeader,
        input: &mut ruhtsjdk::htsjdk::samtools::util::OrderedSpill<'_>,
        count: usize,
    ) -> io::Result<bool> {
        self.writer
            .as_mut()
            .expect("open writer")
            .tryWriteOrderedRun(header, input, count)
    }

    pub(super) fn add_site_record(&mut self, record: VCFSiteRecord) -> io::Result<()> {
        match record {
            VCFSiteRecord::Parsed(vc) => self.add(*vc),
            VCFSiteRecord::Plain(site) => {
                if !self
                    .writer
                    .as_mut()
                    .expect("open writer")
                    .tryWritePlainSite(&site)?
                {
                    self.add(site.materialize()?)?;
                }
                Ok(())
            }
        }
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
    use ruhtsjdk::htsjdk::tribble::AbstractFeatureReader;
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
