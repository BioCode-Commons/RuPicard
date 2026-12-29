//! Port of picard/vcf/MergeVcfs.java (owner T05).
use super::gather_vcfs::{add_comments, unroll_vcf_paths};
use crate::helpers::exceptions;
use crate::helpers::paths::absolute_path;
use crate::helpers::progress::position_logger;
use crate::picard::cmdline::command_line_program::{
    NativeResult, check_files, local_path, refuse_input,
};
use ruhtsjdk::htsjdk::{
    samtools::{
        SamReaderFactory,
        util::{CloseableIterator, IOUtil, MergingIterator},
    },
    tribble::{CloseableTribbleIterator, SimpleFeature},
    variant::{
        variantcontext::{
            VariantContext, VariantContextComparator,
            writer::{Options, VariantContextWriterBuilder},
        },
        vcf::{VCFHeader, VCFUtils},
    },
};
use std::{
    cell::{Cell, RefCell},
    rc::Rc,
};

const SEQ_DICT_REQUIRED: &str = "A sequence dictionary must be available (either through the input file or by setting it explicitly).";
const COMPARATOR_NAME: &str = "htsjdk.variant.variantcontext.VariantContextComparator";

pub struct MergeVcfs {
    pub create_index: bool,
    pub reference_sequence: Option<String>,
}

impl Default for MergeVcfs {
    fn default() -> Self {
        Self::new()
    }
}

// The merging iterator keeps the previous key for its order check. Keep
// only the location after taking the row, without materializing genotypes.
#[derive(Clone)]
struct Row {
    location: SimpleFeature,
    value: Rc<Cell<Option<VariantContext>>>,
}

type Failure = RefCell<Option<Box<dyn std::error::Error>>>;

struct Source<'a> {
    cursor: Box<dyn CloseableTribbleIterator<VariantContext> + 'a>,
    failure: &'a Failure,
}
impl Iterator for Source<'_> {
    type Item = Row;
    fn next(&mut self) -> Option<Row> {
        if self.failure.borrow().is_some() {
            return None;
        }
        match self.cursor.next()? {
            Ok(value) => Some(Row {
                location: SimpleFeature::new(value.getContig(), value.getStart(), value.getEnd()),
                value: Rc::new(Cell::new(Some(value))),
            }),
            Err(error) => {
                self.failure.replace(Some(error.into()));
                None
            }
        }
    }
}
impl CloseableIterator for Source<'_> {
    fn hasNext(&mut self) -> bool {
        self.failure.borrow().is_none() && self.cursor.hasNext()
    }
    fn close(&mut self) {
        self.cursor.close();
    }
}

#[allow(non_snake_case)]
impl MergeVcfs {
    pub fn new() -> Self {
        Self {
            create_index: true,
            reference_sequence: None,
        }
    }

    pub fn doWork(
        &self,
        inputs: &[String],
        output: &str,
        dict: Option<&str>,
        comments: &[String],
    ) -> NativeResult<i32> {
        let paths = unroll_vcf_paths(inputs, true)?;
        let mut dictionary = if let Some(path) = dict {
            let reference = self
                .reference_sequence
                .as_deref()
                .map(local_path)
                .transpose()?;
            let h = SamReaderFactory::makeDefault()
                .referenceSequenceNullable(
                    crate::helpers::hts_records::absolute_reference(reference.as_deref())?
                        .as_deref(),
                )?
                .getFileHeaderPath(IOUtil::absolutePath(local_path(path)?)?)?;
            Some(h.getSequenceDictionary().clone())
        } else {
            None
        };

        let failure = Failure::default();
        // Stable slots allow a cursor per input to borrow its reader. Construct
        // each iterator before opening the next input, matching Java lookahead.
        let mut readers = Vec::with_capacity(paths.len());
        readers.resize_with(paths.len(), || None);
        let mut sources = Vec::new();
        let mut headers = Vec::new();
        let mut samples = Vec::new();
        let mut comparator: Option<VariantContextComparator> = None;
        for (path, slot) in paths.iter().zip(&mut readers) {
            IOUtil::assertFileIsReadable(path)?;
            let reader = slot.insert(super::vcf_format_converter::open_variant_reader(
                path, false,
            )?);
            let mut header = reader.getFileHeader().clone();
            if header.getContigLines().is_empty() {
                header.setSequenceDictionary(
                    dictionary
                        .as_ref()
                        .ok_or_else(|| exceptions::illegal_argument(SEQ_DICT_REQUIRED))?,
                )?;
            }
            if let Some(cmp) = &comparator {
                if !cmp.isCompatible(header.getContigLines()) {
                    return Err(exceptions::error("java.lang.IllegalArgumentException", format!("The contig entries in input path {} are not compatible with the others.",
                        absolute_path(path.as_ref()).display()
                    )).into());
                }
            } else {
                comparator = Some(header.getVCFRecordComparator()?);
            }
            if dictionary.is_none() {
                dictionary = header.getSequenceDictionary()?;
            }
            let names = header.getSampleNamesInOrder().unwrap_or_default();
            if samples.is_empty() {
                samples.extend_from_slice(names);
            } else if samples != names {
                return Err(exceptions::error(
                    "java.lang.IllegalArgumentException",
                    format!(
                        "Input path {} has sample entries that don't match the other files.",
                        absolute_path(path.as_ref()).display()
                    ),
                )
                .into());
            }
            if headers.is_empty() {
                add_comments(&mut header, "MergeVcfs.comment", comments)?;
            }
            headers.push(header);
            sources.push(Source {
                cursor: reader.streamingIterator()?,
                failure: &failure,
            });
        }
        if self.create_index && dictionary.is_none() {
            return Err(exceptions::error(
                "picard.PicardException",
                format!("Index creation failed. {SEQ_DICT_REQUIRED}"),
            )
            .into());
        }
        let names: Vec<_> = paths
            .iter()
            .map(|p| p.to_str().ok_or("Non-UTF8 VCF input"))
            .collect::<Result<_, _>>()?;
        check_files(&names, None)?;
        refuse_input(&names, output)?;
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setOutputFile(output)?
            .setReferenceDictionary(dictionary)
            .modifyOption(Options::INDEX_ON_THE_FLY, self.create_index);
        let mut writer = builder.build()?;
        let metadata = VCFUtils::smartMergeHeaders(&mut headers, false)?;
        writer.writeHeader(&VCFHeader::fromMetaDataAndSamples(metadata, samples)?)?;
        let cmp = comparator.ok_or("One or more CloseableIterators must be provided.")?;
        let compare = |a: &Row, b: &Row| {
            if failure.borrow().is_some() {
                return 0;
            }
            match cmp.compare(&a.location, &b.location) {
                Ok(order) => order,
                Err(e) => {
                    failure.replace(Some(e.into()));
                    0
                }
            }
        };
        let mut merged = MergingIterator::withComparatorName(compare, sources, COMPARATOR_NAME)?;
        if let Some(error) = failure.take() {
            return Err(error);
        }
        let mut progress = position_logger("MergeVcfs", 10_000, "Processed", "records");
        while merged.hasNext() {
            let row = merged.nextOrError();
            // A read or comparator exception precedes the write, even when a
            // previous record was already removed from the priority queue.
            if let Some(error) = failure.take() {
                return Err(error);
            }
            let context = row?.value.take().ok_or("VCF row was already consumed")?;
            let place = progress.place(&context);
            writer.add(context)?;
            place.record();
        }
        merged.close();
        writer.close()?;
        Ok(0)
    }
}
