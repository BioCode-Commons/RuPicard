//! Port of picard/vcf/MergeVcfs.java (owner T05).
use super::{
    gather_vcfs::{add_comments, unroll_vcf_paths},
    vcf_format_converter::{CopyCursor, CopyInput, VariantOutput},
};
use crate::picard::cmdline::command_line_program::{NativeResult, check_output_alias, local_path};
use ruhtsjdk::htsjdk::{
    samtools::{
        SamReaderFactory,
        util::{CloseableIterator, IOUtil, Locatable, MergingIterator},
    },
    variant::{
        variantcontext::{
            VariantContextComparator,
            writer::{Options, VariantContextWriterBuilder},
        },
        vcf::{VCFHeader, VCFSiteRecord, VCFUtils},
    },
};
use std::{
    cell::{OnceCell, RefCell},
    collections::{HashMap, VecDeque},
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

// A cursor advances before yielding its previous record. Keep those records
// in input order per source, and let the merge queue retain only locations.
// Its previous-row check can then clone a key without copying VCF payloads.
type Pending = RefCell<VecDeque<VCFSiteRecord>>;
type Failure = RefCell<Option<Box<dyn std::error::Error>>>;

#[derive(Clone)]
struct Row<'a> {
    contig: Option<Rc<str>>,
    rank: Option<i32>,
    start: i32,
    end: i32,
    pending: &'a Pending,
}
impl Locatable for Row<'_> {
    fn getContig(&self) -> Option<&str> {
        self.contig.as_deref()
    }
    fn getStart(&self) -> i32 {
        self.start
    }
    fn getEnd(&self) -> i32 {
        self.end
    }
}

struct Source<'a> {
    cursor: CopyCursor<'a>,
    failure: &'a Failure,
    pending: &'a Pending,
    ranks: &'a HashMap<String, i32>,
    contig: Option<Rc<str>>,
    rank: Option<i32>,
}
impl<'a> Iterator for Source<'a> {
    type Item = Row<'a>;
    fn next(&mut self) -> Option<Self::Item> {
        if self.failure.borrow().is_some() {
            return None;
        }
        match self.cursor.next()? {
            Ok(value) => {
                let name = value.getContig();
                if name != self.contig.as_deref() {
                    self.contig = name.map(Rc::from);
                    self.rank = name.and_then(|n| self.ranks.get(n)).copied();
                }
                let row = Row {
                    contig: self.contig.clone(),
                    rank: self.rank,
                    start: value.getStart(),
                    end: value.getEnd(),
                    pending: self.pending,
                };
                self.pending.borrow_mut().push_back(value);
                Some(row)
            }
            Err(error) => {
                self.failure.replace(Some(error.into()));
                None
            }
        }
    }
}
impl CloseableIterator for Source<'_> {
    fn hasNext(&mut self) -> bool {
        self.failure.borrow().is_none() && self.cursor.has_next()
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
        self.run(inputs, output, dict, comments)
            .map_err(super::vcf_format_converter::command_failure)
    }

    fn run(
        &self,
        inputs: &[String],
        output: &str,
        dict: Option<&str>,
        comments: &[String],
    ) -> NativeResult<i32> {
        let paths = unroll_vcf_paths(inputs)?;
        let mut dictionary = if let Some(path) = dict {
            let reference = self
                .reference_sequence
                .as_deref()
                .map(local_path)
                .transpose()?;
            use ruhtsjdk::htsjdk::{
                io::{HtsPath, IOPath},
                samtools::{SamReaderError, SamReaderFactoryError},
            };
            let path = HtsPath::new(path)?.toPath()?.to_owned();
            let h = SamReaderFactory::makeDefault()
                .referenceSequenceNullable(reference.as_deref())?
                .getFileHeaderPath(&path)
                .map_err(|error| -> Box<dyn std::error::Error> {
                    if matches!(&error, SamReaderFactoryError::Reader(SamReaderError::Io(e)) if e.kind() == std::io::ErrorKind::NotFound) {
                        let absolute = std::path::absolute(&path).unwrap_or_else(|_| path.clone());
                        return format!("htsjdk.samtools.util.RuntimeIOException: java.io.FileNotFoundException: {} (No such file or directory)", absolute.display()).into();
                    }
                    error.into()
                })?;
            Some(h.getSequenceDictionary().clone())
        } else {
            None
        };

        let failure = Failure::default();
        // Stable slots allow a cursor per input to borrow its reader. Construct
        // each iterator before opening the next input, matching Java lookahead.
        let mut readers = Vec::with_capacity(paths.len());
        readers.resize_with(paths.len(), || None);
        let ranks = OnceCell::new();
        let pending: Vec<Pending> = (0..paths.len())
            .map(|_| RefCell::new(VecDeque::with_capacity(2)))
            .collect();
        let mut sources = Vec::new();
        let mut headers = Vec::new();
        let mut samples = Vec::new();
        let mut comparator: Option<VariantContextComparator> = None;
        for ((path, slot), queue) in paths.iter().zip(&mut readers).zip(&pending) {
            IOUtil::assertFileIsReadable(path)?;
            let reader = slot.insert(CopyInput::open(
                path,
                CopyInput::text_output(output),
                false,
            )?);
            let mut header = reader.header().clone();
            if header.getContigLines().is_empty() {
                header.setSequenceDictionary(dictionary.as_ref().ok_or_else(|| {
                    format!("java.lang.IllegalArgumentException: {SEQ_DICT_REQUIRED}")
                })?)?;
            }
            if let Some(cmp) = &comparator {
                if !cmp.isCompatible(header.getContigLines()) {
                    return Err(format!(
                        "java.lang.IllegalArgumentException: The contig entries in input path {} are not compatible with the others.",
                        std::path::absolute(path)?.display()
                    )
                    .into());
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
                return Err(format!(
                    "java.lang.IllegalArgumentException: Input path {} has sample entries that don't match the other files.",
                    std::path::absolute(path)?.display()
                )
                .into());
            }
            if headers.is_empty() {
                add_comments(&mut header, "MergeVcfs.comment", comments)?;
            }
            // The first header has passed the comparator's duplicate checks.
            let ranks = ranks.get_or_init(|| {
                header
                    .getContigLines()
                    .into_iter()
                    .map(|line| (line.getID().to_owned(), line.getContigIndex()))
                    .collect()
            });
            headers.push(header);
            sources.push(Source {
                cursor: reader.iterator()?,
                failure: &failure,
                pending: queue,
                ranks,
                contig: None,
                rank: None,
            });
        }
        if self.create_index && dictionary.is_none() {
            return Err(format!("Index creation failed. {SEQ_DICT_REQUIRED}").into());
        }
        let names: Vec<_> = paths
            .iter()
            .map(|p| p.to_str().ok_or("Non-UTF8 VCF input"))
            .collect::<Result<_, _>>()?;
        // Let the writer report output-open failures, while retaining
        // inode-based protection for each expanded input.
        check_output_alias(&names, output)?;
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setOutputFile(output)?
            .setReferenceDictionary(dictionary)
            .modifyOption(Options::INDEX_ON_THE_FLY, self.create_index);
        let mut writer = VariantOutput::build(&mut builder, output)?;
        let metadata = VCFUtils::smartMergeHeaders(&mut headers, false)?;
        writer.writeHeader(&VCFHeader::fromMetaDataAndSamples(metadata, samples)?)?;
        let cmp = comparator.ok_or("One or more CloseableIterators must be provided.")?;
        let compare = |a: &Row, b: &Row| {
            if failure.borrow().is_some() {
                return 0;
            }
            if let (Some(left), Some(right)) = (a.rank, b.rank) {
                // Preserve the signed Java subtraction, including overflow.
                return if left == right {
                    a.start.wrapping_sub(b.start)
                } else {
                    left.wrapping_sub(right)
                };
            }
            // Reading an unknown contig is legal until it is compared.
            match cmp.compare(a, b) {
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
        while merged.hasNext() {
            let row = merged.nextOrError();
            // A read or comparator exception precedes the write, even when a
            // previous record was already removed from the priority queue.
            if let Some(error) = failure.take() {
                return Err(error);
            }
            let record = row?
                .pending
                .borrow_mut()
                .pop_front()
                .ok_or("VCF row was already consumed")?;
            writer.add_site_record(record)?;
        }
        merged.close();
        writer.close()?;
        Ok(0)
    }
}
