//! Port of picard/vcf/VcfFormatConverter.java (owner: T05).

use crate::helpers::exceptions;
use crate::helpers::progress::{PositionLogger, position_logger};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::writer::{Options, VariantContextWriter, VariantContextWriterBuilder},
    vcf::{BCFCopyReader, VCFFileReader, VCFHeader, VCFReader},
};
use std::path::Path;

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
        let mut progress = position_logger("VcfFormatConverter", 10_000, "Processed", "records");
        if VCFFileReader::isBCF(input) && VCFFileReader::isBCF(output) {
            let reader = BCFCopyReader::open(Path::new(input), require_index)?;
            let mut writer = self.writer(reader.getFileHeader(), output)?;
            writer.copyBCF(reader.afterEach(move |contig, start| {
                progress.recordPosition(Some(contig), start);
            }))?;
            writer.close()?;
            return Ok(0);
        }
        let mut reader = open_variant_reader(input, require_index)?;
        let mut writer = self.writer(reader.getFileHeader(), output)?;
        copy_records(&mut reader, &mut writer, output, progress)?;
        reader.close()?;
        writer.close()?;
        Ok(0)
    }

    /// The new output with its header
    fn writer(
        &self,
        input: &VCFHeader,
        output: &str,
    ) -> NativeResult<Box<dyn VariantContextWriter>> {
        // VCFHeader's copy constructor rebuilds the metadata and sample indexes.
        let header = VCFHeader::copy(input);
        let dictionary = header.getSequenceDictionary()?;
        if self.create_index && dictionary.is_none() {
            return Err(exceptions::error("picard.PicardException", "A sequence dictionary must be available in the input file when creating indexed output.").into());
        }
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setOutputFile(output)?
            .setReferenceDictionary(dictionary)
            .modifyOption(Options::INDEX_ON_THE_FLY, self.create_index);
        let mut writer = builder.build()?;
        writer.writeHeader(&header)?;
        Ok(writer)
    }
}

/// Forward each context without forcing lazy genotypes to decode.
pub(super) fn copy_records(
    reader: &mut VCFFileReader,
    writer: &mut dyn VariantContextWriter,
    output: &str,
    mut progress: PositionLogger,
) -> NativeResult<()> {
    let mut iterator = if VCFFileReader::isBCF(output) {
        reader.iterator()?
    } else {
        reader.streamingIterator()?
    };
    for record in iterator.by_ref() {
        let context = record?;
        let place = progress.place(&context);
        writer.add(context)?;
        place.record();
    }
    iterator.close();
    Ok(())
}

pub(super) fn open_variant_reader(
    path: impl AsRef<Path>,
    require_index: bool,
) -> NativeResult<VCFFileReader> {
    Ok(VCFFileReader::withRequirement(path, require_index)?)
}
