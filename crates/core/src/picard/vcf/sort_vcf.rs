//! Port of picard/vcf/SortVcf.java (owner: T05).

use super::vcf_format_converter::VariantOutput;
use crate::picard::cmdline::command_line_program::{NativeResult, check_files, local_path};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMSequenceDictionary, SamReaderFactory, ValidationStringency,
        util::{IOUtil, SortingCollection, SortingCollectionCodec, SortingError},
    },
    variant::{
        variantcontext::{
            VariantContext,
            writer::{Options, VariantContextWriterBuilder},
        },
        vcf::{VCFFileReader, VCFHeader, VCFHeaderLineError, VCFReader, VCFRecordCodec, VCFUtils},
    },
};
use std::{
    cell::Cell,
    collections::HashMap,
    fs,
    io::{self, Read, Write},
    path::PathBuf,
    rc::Rc,
    sync::Arc,
};

pub struct SortVcf {
    pub create_index: bool,
    pub reference_sequence: Option<String>,
}

impl Default for SortVcf {
    fn default() -> Self {
        Self::new()
    }
}

// Sort the dictionary rank and start instead of repeatedly hashing contig
// names and moving entire VariantContexts. A missing rank is only an error
// when the comparator actually examines the record.
#[derive(Clone)]
struct SortRecord {
    key: Option<(i32, i32)>,
    variant: Box<VariantContext>,
}

impl SortRecord {
    fn new(variant: VariantContext, ranks: &HashMap<String, i32>) -> Self {
        let key = ranks
            .get(variant.getContig())
            .map(|&rank| (rank, variant.getStart()));
        Self {
            key,
            variant: Box::new(variant),
        }
    }
}

#[derive(Clone)]
struct SortCodec {
    inner: VCFRecordCodec,
    ranks: Rc<HashMap<String, i32>>,
}

impl SortingCollectionCodec<SortRecord> for SortCodec {
    fn setInputStream(&mut self, stream: &mut dyn Read) -> io::Result<()> {
        self.inner.setInputStream(stream)
    }

    fn encode(&mut self, value: &SortRecord, stream: &mut dyn Write) -> io::Result<()> {
        self.inner.encode(&value.variant, stream)
    }

    fn decode(&mut self, stream: &mut dyn Read) -> io::Result<Option<SortRecord>> {
        Ok(self
            .inner
            .decode(stream)?
            .map(|row| SortRecord::new(row, &self.ranks)))
    }
}

type Compare = Box<dyn Fn(&SortRecord, &SortRecord) -> i32>;

struct SortedOutput {
    records: SortingCollection<SortRecord, SortCodec, Compare>,
    failure: Rc<Cell<Option<VCFHeaderLineError>>>,
}

// SortingCollection's comparator cannot return an error. Surface a missing
// contig at the operation that first compares it, including a spill or merge.
fn checked<T>(
    failure: &Cell<Option<VCFHeaderLineError>>,
    result: Result<T, SortingError>,
) -> NativeResult<T> {
    if let Some(error) = failure.take() {
        return Err(error.into());
    }
    Ok(result?)
}

#[allow(non_snake_case)]
impl SortVcf {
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
        max_records: i32,
        tmp_dirs: &[String],
    ) -> NativeResult<i32> {
        let paths: Vec<_> = inputs.iter().map(String::as_str).chain(dict).collect();
        check_files(&paths, None)?;
        let dictionary = if let Some(path) = dict {
            let reference = self
                .reference_sequence
                .as_deref()
                .map(local_path)
                .transpose()?;
            let header = SamReaderFactory::makeDefault()
                .referenceSequenceNullable(reference.as_deref())?
                .getFileHeader(path)?;
            Some(header.getSequenceDictionary().clone())
        } else {
            None
        };

        let mut samples = Vec::new();
        let (readers, mut headers) =
            Self::collectFileReadersAndHeaders(inputs, &mut samples, dictionary)?;
        let merged = VCFUtils::smartMergeHeaders(&mut headers, false)?;
        let header = Arc::new(VCFHeader::fromMetaDataAndSamples(merged, samples)?);
        let sorted = Self::sortInputs(readers, &header, max_records, tmp_dirs)?;
        // Preserve the original late output check and protect input aliases.
        check_files(&paths, Some(output))?;
        self.writeSortedOutput(output, &header, sorted)?;
        Ok(0)
    }

    fn collectFileReadersAndHeaders(
        inputs: &[String],
        samples: &mut Vec<String>,
        mut dictionary: Option<SAMSequenceDictionary>,
    ) -> NativeResult<(Vec<VCFFileReader>, Vec<VCFHeader>)> {
        let mut readers = Vec::with_capacity(inputs.len());
        let mut headers = Vec::with_capacity(inputs.len());
        for path in inputs {
            let reader = super::vcf_format_converter::open_variant_reader(path, false)?;
            let mut header = reader.getFileHeader().clone();
            if let Some(current) = header.getSequenceDictionary()?.filter(|d| !d.isEmpty()) {
                if let Some(expected) = &dictionary {
                    expected.assertSameDictionary(&current).map_err(|message| {
                        format!("java.lang.IllegalArgumentException: java.lang.AssertionError: {message}")
                    })?;
                } else {
                    dictionary = Some(current);
                }
            } else if let Some(expected) = &dictionary {
                header.setSequenceDictionary(expected)?;
            } else {
                return Err(format!(
                    "java.lang.IllegalArgumentException: Sequence dictionary was missing or empty for the VCF: {} Please add a sequence dictionary to this VCF or specify SEQUENCE_DICTIONARY.",
                    std::path::absolute(path)?.display()
                ).into());
            }

            // Picard uses sorted sample names here, and an empty first list
            // can still be populated by a later input.
            let names = header.getSampleNamesInOrder().unwrap_or_default();
            if samples.is_empty() {
                samples.extend_from_slice(names);
            } else if samples.as_slice() != names {
                return Err(format!(
                    "java.lang.IllegalArgumentException: Input file {} has sample names that don't match the other files.",
                    std::path::absolute(path)?.display()
                ).into());
            }
            readers.push(reader);
            headers.push(header);
        }
        Ok((readers, headers))
    }

    fn sortInputs(
        readers: Vec<VCFFileReader>,
        header: &Arc<VCFHeader>,
        max_records: i32,
        tmp_dirs: &[String],
    ) -> NativeResult<SortedOutput> {
        let allow_missing =
            SamReaderFactory::makeDefault().validationStringency() != ValidationStringency::STRICT;
        let codec = VCFRecordCodec::withMissingFields(Arc::clone(header), allow_missing)?;
        let order = header.getVCFRecordComparator()?;
        let ranks: Rc<HashMap<_, _>> = Rc::new(
            header
                .getContigLines()
                .into_iter()
                .map(|line| (line.getID().to_owned(), line.getContigIndex()))
                .collect(),
        );
        let codec = SortCodec {
            inner: codec,
            ranks: Rc::clone(&ranks),
        };
        let failure = Rc::new(Cell::new(None));
        let reported = Rc::clone(&failure);
        // Equal starts remain equal. Stable in-memory runs and the spill
        // reader's run-number tie breaker preserve insertion order.
        let compare: Compare = Box::new(move |a, b| {
            if let (Some((rank_a, start_a)), Some((rank_b, start_b))) = (a.key, b.key) {
                return if rank_a == rank_b {
                    start_a.wrapping_sub(start_b)
                } else {
                    rank_a.wrapping_sub(rank_b)
                };
            }
            order
                .compare(a.variant.as_ref(), b.variant.as_ref())
                .unwrap_or_else(|error| {
                    reported.set(Some(error));
                    0
                })
        });
        let directories = if tmp_dirs.is_empty() {
            vec![IOUtil::getDefaultTmpDir()]
        } else {
            tmp_dirs.iter().map(PathBuf::from).collect()
        };
        for directory in &directories {
            // Picard defers a directory creation error until a spill needs it.
            let _ = fs::create_dir_all(directory);
        }
        let mut records =
            SortingCollection::newInstanceFromPaths(codec, compare, max_records, directories)?;
        for mut reader in readers {
            for row in reader.iterator()? {
                checked(&failure, records.add(SortRecord::new(row?, &ranks)))?;
            }
            reader.close()?;
        }
        Ok(SortedOutput { records, failure })
    }

    fn writeSortedOutput(
        &self,
        output: &str,
        header: &VCFHeader,
        mut sorted: SortedOutput,
    ) -> NativeResult<()> {
        // Only the spill codec inherits lenient validation. The final
        // writer receives an explicit option set containing at most INDEX.
        let options = self.create_index.then_some(Options::INDEX_ON_THE_FLY);
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setReferenceDictionary(header.getSequenceDictionary()?)
            .setOptions(options)
            .setOutputFile(output)?;
        let mut writer = VariantOutput::build(&mut builder, output)?;
        writer.writeHeader(header)?;
        // iterator() can spill the final run or sort the in-memory records.
        // Java does this only after opening the output and writing its header.
        let rows = checked(&sorted.failure, sorted.records.iterator())?;
        for row in rows {
            writer.add(*checked(&sorted.failure, row)?.variant)?;
        }
        writer.close()?;
        Ok(())
    }
}
