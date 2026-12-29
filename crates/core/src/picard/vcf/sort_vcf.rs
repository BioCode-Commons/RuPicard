//! Port of picard/vcf/SortVcf.java (owner: T05).

use super::vcf_format_converter::VariantOutput;
use crate::picard::cmdline::command_line_program::{
    NativeResult, check_files, check_output_alias, local_path,
};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMSequenceDictionary, SamReaderFactory, ValidationStringency,
        util::{IOUtil, Locatable, SortingCollection, SortingCollectionCodec, SortingError},
    },
    variant::{
        variantcontext::writer::{Options, VariantContextWriterBuilder},
        vcf::{
            VCFFileReader, VCFHeader, VCFHeaderLineError, VCFReader, VCFRecordCodec, VCFSiteReader,
            VCFSiteRecord, VCFUtils,
        },
    },
};
use std::{
    cell::Cell,
    collections::{HashMap, VecDeque},
    fs,
    io::{self, Read, Write},
    path::{Path, PathBuf},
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

enum SortInput {
    Binary(VCFFileReader),
    Text(VCFSiteReader),
}
impl SortInput {
    fn open(path: &str, text_sort: bool) -> NativeResult<(Self, VCFHeader)> {
        if VCFFileReader::isBCF(path) && !text_sort {
            let reader = super::vcf_format_converter::open_variant_reader(path, false)?;
            let header = reader.getFileHeader().clone();
            return Ok((Self::Binary(reader), header));
        }
        let reader = if text_sort {
            VCFFileReader::openCopySitesWithRequirement(Path::new(path), false)?
        } else {
            VCFFileReader::openSites(Path::new(path))?
        };
        super::vcf_format_converter::check_compressed_header(Path::new(path))?;
        let header = reader
            .getHeader()
            .expect("checked VCF header")
            .as_ref()
            .clone();
        Ok((Self::Text(reader), header))
    }

    fn visit(self, mut accept: impl FnMut(VCFSiteRecord) -> NativeResult<()>) -> NativeResult<()> {
        match self {
            Self::Binary(mut reader) => {
                for record in reader.iterator()? {
                    accept(VCFSiteRecord::parsed(record?))?;
                }
                reader.close()?;
            }
            Self::Text(mut reader) => {
                for record in reader.iterator()? {
                    accept(record?)?;
                }
                reader.close()?;
            }
        }
        Ok(())
    }
}

// Sort the dictionary rank and start instead of repeatedly hashing contig
// names and moving entire VariantContexts. A missing rank is only an error
// when the comparator actually examines the record.
#[derive(Clone)]
struct SortRecord {
    key: Option<(i32, i32)>,
    variant: VCFSiteRecord,
}

impl SortRecord {
    fn new(variant: VCFSiteRecord, ranks: &HashMap<String, i32>) -> Self {
        let key = ranks
            .get(variant.getContig().expect("VCF contig"))
            .map(|&rank| (rank, variant.getStart()));
        Self { key, variant }
    }
}

// Capture actual encoded order, including the stable order of ties. Only
// exceptional rows require the ordinary second decode and encode. Bound
// their ordinal list so dense INFO files incur no unbounded memory cost.
#[derive(Default)]
struct OrderedSites {
    count: usize,
    previous: Option<(i32, i32)>,
    ordinary: VecDeque<usize>,
    ends: VecDeque<usize>,
    offset: usize,
}
impl OrderedSites {
    fn observe(&mut self, row: &SortRecord) -> bool {
        let Some(key) = row.key else { return false };
        if key.0 < 0 || key.1 <= 0 || self.previous.is_some_and(|old| old > key) {
            return false;
        }
        if !matches!(&row.variant,VCFSiteRecord::Plain(site) if site.has_plain_info()) {
            if self.ordinary.len() >= 65536 {
                return false;
            }
            self.ordinary.push_back(self.count);
        }
        self.previous = Some(key);
        self.count += 1;
        *self.ends.back_mut().expect("open spill") = self.count;
        true
    }
}

struct SortCodec {
    inner: VCFRecordCodec,
    ranks: Rc<HashMap<String, i32>>,
    replay: Option<Box<OrderedSites>>,
}

impl Clone for SortCodec {
    fn clone(&self) -> Self {
        // Each run reader gets a fresh codec. Replay state belongs to the
        // single encoder that observed the complete sequence of runs.
        Self {
            inner: self.inner.clone(),
            ranks: Rc::clone(&self.ranks),
            replay: None,
        }
    }
}

impl SortingCollectionCodec<SortRecord> for SortCodec {
    // Encode a spill by source index so record ownership stays in allocation
    // order. Small and non-total comparisons use the original stable comparator.
    fn spillOrder(rows: &[SortRecord]) -> Option<Vec<usize>> {
        if rows.len() < 8192 || usize::BITS < 64 {
            return None;
        }
        let shift = (rows.len() - 1).ilog2() + 1;
        let mask = (1usize << shift) - 1;
        let mut keys = Vec::with_capacity(rows.len());
        let mut variation = 0;
        let mut last = 0;
        let mut sorted = true;
        for (i, row) in rows.iter().enumerate() {
            let (rank, start) = row.key?;
            // Negative endpoints or a missing dictionary rank can change the
            // wrapping Java comparator or its error. Decline the entire run.
            let key = usize::try_from(rank).ok()?.checked_shl(32)? | usize::try_from(start).ok()?;
            if key > usize::MAX >> shift {
                return None;
            }
            if i != 0 {
                variation |= last ^ key;
                sorted &= key >= last;
            }
            last = key;
            keys.push((key << shift) | i);
        }
        if !sorted {
            // Stable least-significant-byte passes. Skip invariant bytes.
            // The input position stays attached and never participates in a
            // comparison. Equal coordinates remain in their original order.
            let mut tmp = vec![0; keys.len()];
            let mut offset = shift;
            while variation != 0 {
                if variation & 255 != 0 {
                    let mut next = [0usize; 256];
                    for &x in &keys {
                        next[(x >> offset) & 255] += 1;
                    }
                    let mut pos = 0;
                    for slot in &mut next {
                        let n = *slot;
                        *slot = pos;
                        pos += n;
                    }
                    for &x in &keys {
                        let bucket = &mut next[(x >> offset) & 255];
                        tmp[*bucket] = x;
                        *bucket += 1;
                    }
                    std::mem::swap(&mut keys, &mut tmp);
                }
                variation >>= 8;
                offset += 8;
            }
        }
        for key in &mut keys {
            *key &= mask;
        }
        Some(keys)
    }

    fn setInputStream(&mut self, stream: &mut dyn Read) -> io::Result<()> {
        self.inner.setInputStream(stream)
    }

    fn setOutputStream(&mut self, stream: &mut dyn Write) -> io::Result<()> {
        self.inner.setOutputStream(stream)?;
        if let Some(plan) = &mut self.replay {
            plan.ends.push_back(plan.count);
        }
        Ok(())
    }

    fn encode(&mut self, value: &SortRecord, stream: &mut dyn Write) -> io::Result<()> {
        self.inner.encodeSiteRecord(&value.variant, stream)?;
        if self
            .replay
            .as_mut()
            .is_some_and(|plan| !plan.observe(value))
        {
            self.replay = None;
        }
        Ok(())
    }

    fn decode(&mut self, stream: &mut dyn Read) -> io::Result<Option<SortRecord>> {
        Ok(self
            .inner
            .decodeSiteRecord(stream)
            .map_err(io::Error::other)?
            .map(|row| SortRecord::new(row, &self.ranks)))
    }
}

// Keep the concrete comparator through run generation and merge. This lets
// Rust inline the common rank/start comparison without changing fallback
// comparisons or the spill reader's tie breaker.
struct SortedOutput<F> {
    records: SortingCollection<SortRecord, SortCodec, F>,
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
        self.run(inputs, output, dict, Some(max_records), tmp_dirs)
    }

    /// CLI arguments can explicitly null a boxed Java setting. Delay unboxing
    /// until Picard has completed the corresponding input checks.
    pub fn run_with_options(
        &self,
        inputs: &[String],
        output: &str,
        dict: Option<&str>,
        max_records: Option<i32>,
        tmp_dirs: &[String],
    ) -> NativeResult<i32> {
        self.run(inputs, output, dict, max_records, tmp_dirs)
            .map_err(super::vcf_format_converter::command_failure)
    }

    fn run(
        &self,
        inputs: &[String],
        output: &str,
        dict: Option<&str>,
        max_records: Option<i32>,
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
        // Only a single text input can be sorted without merging sample
        // columns or handing the genotype data to a binary writer.
        let text_sort =
            inputs.len() == 1 && (output.ends_with(".vcf") || output.ends_with(".vcf.gz"));
        let (readers, mut headers) =
            Self::collectFileReadersAndHeaders(inputs, &mut samples, dictionary, text_sort)?;
        let merged = VCFUtils::smartMergeHeaders(&mut headers, false)?;
        let header = Arc::new(VCFHeader::fromMetaDataAndSamples(merged, samples)?);
        let max_records = max_records.ok_or(r#"java.lang.NullPointerException: Cannot invoke "java.lang.Integer.intValue()" because "this.MAX_RECORDS_IN_RAM" is null"#)?;
        let replayable = !self.create_index && output.ends_with(".vcf");
        let sorted = Self::sortInputs(readers, &header, max_records, tmp_dirs, replayable)?;
        // The writer opens the target itself. Keep the alias guard without
        // replacing its FileNotFoundException with a writability precheck.
        check_output_alias(&paths, output)?;
        self.writeSortedOutput(output, &header, sorted)?;
        Ok(0)
    }

    fn collectFileReadersAndHeaders(
        inputs: &[String],
        samples: &mut Vec<String>,
        mut dictionary: Option<SAMSequenceDictionary>,
        text_sort: bool,
    ) -> NativeResult<(Vec<SortInput>, Vec<VCFHeader>)> {
        let mut readers = Vec::with_capacity(inputs.len());
        let mut headers = Vec::with_capacity(inputs.len());
        for path in inputs {
            let (reader, mut header) = SortInput::open(path, text_sort)?;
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
        readers: Vec<SortInput>,
        header: &Arc<VCFHeader>,
        max_records: i32,
        tmp_dirs: &[String],
        replayable: bool,
    ) -> NativeResult<SortedOutput<impl Fn(&SortRecord, &SortRecord) -> i32 + use<>>> {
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
        // A compact site is already in final wire format only under
        // these unchanged sample and genotype headers. Check every source
        // before enabling the spill encoder's sparse ordinal collection.
        let suitable = |h: &VCFHeader| {
            !h.hasGenotypingData() || (h.samplesWereAlreadySorted() && h.hasFormatLine("GT"))
        };
        let replayable = replayable
            && suitable(header)
            && readers.iter().all(|reader| match reader {
                SortInput::Text(r) => r.getHeader().is_some_and(|h| {
                    h.getGenotypeSamples() == header.getGenotypeSamples() && suitable(h)
                }),
                SortInput::Binary(_) => false,
            });
        let codec = SortCodec {
            inner: codec,
            ranks: Rc::clone(&ranks),
            replay: replayable.then(Box::default),
        };
        let failure = Rc::new(Cell::new(None));
        let reported = Rc::clone(&failure);
        // Equal starts remain equal. Stable in-memory runs and the spill
        // reader's run-number tie breaker preserve insertion order.
        let compare = move |a: &SortRecord, b: &SortRecord| {
            if let (Some((rank_a, start_a)), Some((rank_b, start_b))) = (a.key, b.key) {
                return if rank_a == rank_b {
                    start_a.wrapping_sub(start_b)
                } else {
                    rank_a.wrapping_sub(rank_b)
                };
            }
            order
                .compare(&a.variant, &b.variant)
                .unwrap_or_else(|error| {
                    reported.set(Some(error));
                    0
                })
        };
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
        for reader in readers {
            reader
                .visit(|record| checked(&failure, records.add(SortRecord::new(record, &ranks))))?;
        }
        Ok(SortedOutput { records, failure })
    }

    fn writeSortedOutput(
        &self,
        output: &str,
        header: &VCFHeader,
        mut sorted: SortedOutput<impl Fn(&SortRecord, &SortRecord) -> i32>,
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
        checked(&sorted.failure, sorted.records.doneAdding())?;
        // Keep late output failures and the final spill in their original
        // order. Each exceptional row uses the original decoder and writer.
        if sorted.records.try_replay_ordered_runs(
            |codec| {
                codec
                    .replay
                    .take()
                    .filter(|p| p.count > 2 * p.ordinary.len())
            },
            |plan, codec, input| {
                let end = plan.ends.pop_front().expect("known encoded run");
                let mut line = String::new();
                loop {
                    let stop = plan.ordinary.front().copied().unwrap_or(end).min(end);
                    let canonical = stop - plan.offset;
                    if !writer.try_write_ordered_run(header, input, canonical)? {
                        if plan.offset != 0 {
                            return Err(io::Error::other("Writer declined replay after starting"));
                        }
                        return Ok(false);
                    }
                    plan.offset = stop;
                    if stop == end {
                        break;
                    }
                    line.clear();
                    input.read_line(&mut line)?;
                    if !line.ends_with('\n') {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "Incomplete private VCF record",
                        ));
                    }
                    let row = codec
                        .inner
                        .decodeAfterPlainSites(canonical, &mut line.as_bytes())
                        .map_err(io::Error::other)?
                        .ok_or_else(|| io::Error::other("Missing private VCF record"))?;
                    writer.add_site_record(row)?;
                    plan.ordinary.pop_front();
                    plan.offset += 1;
                }
                Ok(true)
            },
        )? {
            writer.close()?;
            return Ok(());
        }
        let rows = checked(&sorted.failure, sorted.records.iterator())?;
        for row in rows {
            writer.add_site_record(checked(&sorted.failure, row)?.variant)?;
        }
        writer.close()?;
        Ok(())
    }
}
