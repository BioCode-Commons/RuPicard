//! Port of picard/sam/RevertSam.java (owner: T21).
#![allow(non_snake_case)]
use crate::{
    helpers::hts_records::AlignmentIo,
    picard::{
        cmdline::command_line_program::{NativeResult, local_path},
        util::{
            graph_utils::map_order,
            tabbed_text_file_with_header_parser::TabbedTextFileWithHeaderParser as Parser,
        },
    },
};
use ruhtsjdk::htsjdk::samtools::{
    BAMRecordCodec, SAMFileHeader, SAMFileWriter, SAMReadGroupRecord, SAMRecord,
    SAMRecordComparator, SAMRecordError, SAMRecordQueryNameComparator, SAMTag, SAMUtils,
    SAMUtilsError, SamReader, SortOrder,
    filter::{FilteringSamIterator, SamRecordFilter},
    util::{
        FastqQualityFormat as Format, FileContext, IOUtil, QualityEncodingDetector as Detector,
        SamQualityRecord, SolexaQualityConverter, SortingCollection, SortingCollectionIterator,
    },
};
use std::{
    cell::OnceCell,
    collections::HashMap,
    iter::Peekable,
    path::{Path, PathBuf},
    rc::Rc,
    sync::Arc,
};
type Header = Arc<SAMFileHeader>;
type Outputs = Vec<(String, PathBuf)>;
type Headers = Vec<(String, Header)>;
type Formats = HashMap<String, Format>;

#[derive(Clone, Copy, Debug)]
pub struct FileType {
    extension: Option<&'static str>,
    description: &'static str,
}
impl FileType {
    pub fn new(s: &str) -> NativeResult<Self> {
        let (extension, description) = match s {
            "sam" => (Some(".sam"), "Generate SAM files."),
            "bam" => (Some(".bam"), "Generate BAM files."),
            "cram" => (Some(".cram"), "Generate CRAM files."),
            "dynamic" => (None, "Generate files based on the extention of INPUT."),
            _ => return Err(format!("ERROR: '{s}' is not a valid value for FileType.").into()),
        };
        Ok(Self {
            extension,
            description,
        })
    }
    pub fn getHelpDoc(&self) -> &'static str {
        self.description
    }
}
pub struct RevertSam<'a> {
    pub input: PathBuf,
    pub output: Option<PathBuf>,
    pub output_map: Option<PathBuf>,
    pub split: bool,
    pub clips: bool,
    pub file_type: FileType,
    pub order: SortOrder,
    pub restore: bool,
    pub dedup: bool,
    pub unmap: bool,
    pub clear: &'a [String],
    pub reverse: Vec<&'a str>,
    pub complement: Vec<&'a str>,
    pub sanitizing: bool,
    pub max_discard: f64,
    pub keep_first: bool,
    pub sample: Option<&'a str>,
    pub library: Option<&'a str>,
    pub io: AlignmentIo,
    pub warnings: u8,
}
fn path(p: &Path) -> NativeResult<&str> {
    p.to_str().ok_or_else(|| "Invalid file name".into())
}
fn id(g: &SAMReadGroupRecord) -> NativeResult<&str> {
    g.getId().ok_or_else(|| "Missing read group ID".into())
}
fn group(r: &SAMRecord) -> NativeResult<&str> {
    id(r.getReadGroup()?.ok_or("java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.SAMReadGroupRecord.getId()\" because the return value of \"htsjdk.samtools.SAMRecord.getReadGroup()\" is null")?)
}
fn ordered<T>(items: &[(String, T)]) -> Vec<usize> {
    let names = items.iter().map(|(k, _)| k.clone()).collect::<Vec<_>>();
    map_order(&names)
}
fn reorder<T>(items: Vec<(String, T)>) -> Vec<(String, T)> {
    let indices = ordered(&items);
    let mut owned: Vec<_> = items.into_iter().map(Some).collect();
    indices
        .into_iter()
        .map(|i| owned[i].take().expect("map key visited twice"))
        .collect()
}
fn restore_clips(rec: &mut SAMRecord) -> Result<(), SAMUtilsError> {
    let Some(bases) = rec.getStringAttribute("XB")? else {
        return Ok(());
    };
    let Some(quals) = rec.getStringAttribute("XQ")?.map(str::to_owned) else {
        return Ok(());
    };
    let sequence = rec.getReadString()? + bases;
    rec.setReadString(sequence.as_str());
    let mut quality =
        SAMUtils::phredToFastq(rec.getBaseQualities())?.unwrap_or_else(|| "null".into());
    quality.push_str(&quals);
    rec.setBaseQualities(SAMUtils::fastqToPhred(quality.as_str())?);
    rec.setAttribute("XB", None)?;
    rec.setAttribute("XQ", None)?;
    Ok(())
}
// The shared native launcher prints Display. HTSJDK errors expose the Java
// exception class separately, so attach it only to uncaught RevertSam errors.
// Keep the original error available to callers through Error::source.
#[derive(Debug)]
struct RevertFailure {
    class: &'static str,
    message: Option<String>,
    cause: Box<dyn std::error::Error>,
}
impl RevertFailure {
    fn wrap(cause: Box<dyn std::error::Error>) -> Box<dyn std::error::Error> {
        use ruhtsjdk::htsjdk::samtools::{
            SAMAttributeError, SAMWriterError, SamReaderError, SamReaderFactoryError,
            filter::FilteringIteratorError,
            util::{IOUtilError, SortingError},
        };
        let (class, message) = if let Some(e) = cause.downcast_ref::<SAMAttributeError>() {
            (e.className(), e.getMessageOrNull().map(str::to_owned))
        } else if let Some(e) = cause.downcast_ref::<SAMRecordError>() {
            (e.className(), e.getMessageOrNull().map(str::to_owned))
        } else if let Some(e) = cause.downcast_ref::<SamReaderError>() {
            (e.className(), e.getMessage())
        } else if let Some(e) = cause.downcast_ref::<SamReaderFactoryError>() {
            (e.className(), e.getMessage())
        } else if let Some(e) = cause.downcast_ref::<FilteringIteratorError>() {
            (e.className(), e.getMessage())
        } else if let Some(e) = cause.downcast_ref::<IOUtilError>() {
            (e.className(), Some(e.getMessage().to_owned()))
        } else if let Some(e) = cause.downcast_ref::<SAMUtilsError>() {
            (e.className(), Some(e.getMessage()))
        } else if let Some(e) = cause.downcast_ref::<SAMWriterError>() {
            (e.className(), e.getMessage())
        } else if let Some(e) = cause.downcast_ref::<SortingError>() {
            (e.className(), e.getMessage())
        } else {
            return cause;
        };
        Box::new(Self {
            class,
            message,
            cause,
        })
    }
}
impl std::fmt::Display for RevertFailure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.class)?;
        if let Some(message) = &self.message {
            write!(f, ": {message}")?;
        }
        Ok(())
    }
}
impl std::error::Error for RevertFailure {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        Some(self.cause.as_ref())
    }
}

impl RevertSam<'_> {
    pub const CLEAR: &'static [&'static str] = &["NM", "UQ", "PG", "MD", "MQ", "SA", "MC", "AS"];
    pub const REVERSE: &'static [&'static str] = SAMRecord::TAGS_TO_REVERSE;
    pub const COMPLEMENT: &'static [&'static str] = SAMRecord::TAGS_TO_REVERSE_COMPLEMENT;
    pub fn customCommandLineValidation(&self) -> NativeResult<Option<Vec<String>>> {
        let mut errors = Vec::new();
        ValidationUtil::validateSanitizeSortOrder(self.sanitizing, self.order, &mut errors);
        ValidationUtil::validateOutputParams(
            self.split,
            self.output.as_deref(),
            self.output_map.as_deref(),
            &mut errors,
        )?;
        if !self.sanitizing && self.keep_first {
            errors.push("KEEP_FIRST_DUPLICATE cannot be used without SANITIZE".to_owned());
        }
        Ok((!errors.is_empty()).then_some(errors))
    }
    pub fn doWork(&mut self) -> NativeResult<i32> {
        self.process().map_err(RevertFailure::wrap)
    }
    fn process(&mut self) -> NativeResult<i32> {
        IOUtil::assertFileIsReadable(&self.input)?;
        if let Some(p) = &self.output {
            ValidationUtil::assertWritable(p, self.split)?;
        }
        let mut reader = self.io.reader(path(&std::path::absolute(&self.input)?)?)?;
        let mut original = reader
            .getFileHeader()
            .ok_or("Missing SAM header")?
            .tryClone()?;
        ValidationUtil::validateHeaderOverrides(&original, self.sample, self.library)?;
        let presorted = Self::isPresorted(&original, self.order, self.sanitizing);
        let mut groups = original.getReadGroups().to_vec();
        if let Some(sample) = self.sample {
            Self::overwriteSample(&mut groups, sample);
        }
        if let Some(library) = self.library {
            Self::overwriteLibrary(&mut groups, library);
        }
        original.setReadGroups(groups);
        let mut single = Self::createOutHeader(&original, self.order, self.unmap);
        for rg in original.getReadGroups() {
            single.addReadGroup(rg.clone())?;
        }
        let single = Arc::new(single);
        let (outputs, headers) = if self.split {
            let groups = original.getReadGroups();
            if groups.is_empty() {
                return Err(format!(
                    "picard.PicardException: {} does not contain Read Groups",
                    self.input.display()
                )
                .into());
            }
            let ext = self
                .file_type
                .extension
                .unwrap_or(Self::getDefaultExtension(path(&self.input)?));
            let outputs = if let Some(f) = &self.output_map {
                Self::readOutputMap(f)?
            } else {
                Self::createOutputMapFromReadGroups(
                    groups,
                    self.output.as_deref().ok_or("OUTPUT is null")?,
                    ext,
                )?
            };
            ValidationUtil::assertAllReadGroupsMapped(&outputs, groups)?;
            (
                outputs,
                Self::createHeaderMap(&original, self.order, self.unmap)?,
            )
        } else {
            (Vec::new(), Vec::new())
        };
        if self.clips && !self.unmap {
            return Err("picard.PicardException: Cannot revert sam file when RESTORE_HARDCLIPS is true and REMOVE_ALIGNMENT_INFORMATION is false.".into());
        }
        let mut out = RevertSamWriter::new(
            self.split,
            &headers,
            &outputs,
            &single,
            self.output.as_deref(),
            presorted,
            &self.io,
        )?;
        let mut sorter = if self.sanitizing {
            Some(RevertSamSorter::new(
                self.split, &headers, single, &self.io,
            )?)
        } else {
            None
        };
        // Cache only valid clear lists. Invalid lists still take the original
        // per-record path, at the original point of validation.
        let clear = self
            .clear
            .iter()
            .map(|tag| SAMTag::makeBinaryTag(tag))
            .collect::<Result<Vec<_>, _>>()
            .ok();
        for item in reader.iterator()? {
            let mut rec = item?;
            if rec.isSecondaryOrSupplementary() {
                continue;
            }
            self.revertSamRecordWithTags(&mut rec, clear.as_deref())?;
            if let Some(sorter) = &mut sorter {
                sorter.add(rec)?;
            } else {
                out.addAlignment(rec)?;
            }
        }
        reader.close()?;
        if let Some(mut sorter) = sorter {
            let formats = self.createReadGroupFormatMap(&original)?;
            if formats.values().any(|&v| v == Format::Solexa) {
                eprintln!("No quality score encoding conversion implemented for Solexa");
                return Ok(-1);
            }
            let (discarded, total) = self.sanitize(&formats, &mut sorter, &mut out)?;
            out.close()?;
            let rate = discarded as f64 / total as f64;
            if rate > self.max_discard {
                return Err(format!("picard.PicardException: Discarded {:.3}% which is above MAX_DISCARD_FRACTION of {:.3}%",rate*100.,self.max_discard*100.).into());
            }
        } else {
            out.close()?;
        }
        Ok(0)
    }
    pub fn getDefaultExtension(input: &str) -> &'static str {
        if input.ends_with(".sam") {
            ".sam"
        } else if input.ends_with(".cram") {
            ".cram"
        } else {
            ".bam"
        }
    }
    fn isPresorted(header: &SAMFileHeader, order: SortOrder, sanitizing: bool) -> bool {
        header.getSortOrder() == order || (order == SortOrder::queryname && sanitizing)
    }
    pub fn revertSamRecord(&mut self, rec: &mut SAMRecord) -> NativeResult<()> {
        self.revertSamRecordWithTags(rec, None)
    }
    fn revertSamRecordWithTags(
        &mut self,
        rec: &mut SAMRecord,
        clear: Option<&[i16]>,
    ) -> NativeResult<()> {
        if self.restore
            && let Some(oq) = rec.getOriginalBaseQualities()?
        {
            rec.setBaseQualities(oq);
            rec.setOriginalBaseQualities(None)?;
        }
        if self.dedup {
            rec.setDuplicateReadFlag(false);
        }
        if !self.unmap {
            return Ok(());
        }
        if rec.getReadNegativeStrandFlag() {
            rec.reverseComplementWithTags(Some(&self.complement), Some(&self.reverse), true)?;
            rec.setReadNegativeStrandFlag(false);
        }
        rec.setReferenceIndex(SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX)?;
        rec.setAlignmentStart(SAMRecord::NO_ALIGNMENT_START);
        rec.setCigarString(SAMRecord::NO_ALIGNMENT_CIGAR);
        rec.setMappingQuality(SAMRecord::NO_MAPPING_QUALITY);
        rec.setInferredInsertSize(0);
        rec.setSecondaryAlignment(false);
        rec.setProperPairFlag(false);
        rec.setReadUnmappedFlag(true);
        rec.setMateAlignmentStart(SAMRecord::NO_ALIGNMENT_START);
        rec.setMateNegativeStrandFlag(false);
        rec.setMateReferenceIndex(SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX)?;
        rec.setMateUnmappedFlag(rec.getReadPairedFlag());
        if self.clips
            && rec.hasAttribute("XB")?
            && rec.hasAttribute("XQ")?
            && let Err(e) = restore_clips(rec)
        {
            if !matches!(
                e.className(),
                "htsjdk.samtools.SAMException" | "htsjdk.samtools.SAMFormatException"
            ) {
                return Err(e.into());
            }
            if self.warnings < 100 {
                eprintln!(
                    "Problem with tag XB or XQ, in read {}",
                    rec.getReadName().unwrap_or("null")
                );
                self.warnings += 1;
                if self.warnings == 100 {
                    eprintln!("No more such warnings will be issued, even if problem persists.");
                }
            }
        }
        if let Some(clear) = clear {
            // The first removal materializes tags and invalidates the BAM block.
            // Once that succeeds, absent tags cannot change any record state.
            if let Some((&first, rest)) = clear.split_first() {
                rec.setAttribute(first, None)?;
                if !rest.is_empty()
                    && rec
                        .tryGetBinaryAttributes()?
                        .is_some_and(|head| head.iter().any(|item| rest.contains(&item.tag())))
                {
                    for &key in rest {
                        rec.setAttribute(key, None)?;
                    }
                }
            }
        } else {
            for tag in self.clear {
                rec.setAttribute(tag.as_str(), None)?;
            }
        }
        Ok(())
    }
    fn sanitize(
        &self,
        formats: &Formats,
        sorter: &mut RevertSamSorter,
        out: &mut RevertSamWriter,
    ) -> NativeResult<(i64, i64)> {
        let mut total = 0i64;
        let mut discarded = 0i64;
        for mut iter in sorter.iterators()? {
            let mut group = Vec::new();
            while iter.peek().is_some() {
                Self::fetchByReadName(&mut iter, &mut group)?;
                let size = group.len() as i64;
                total += size;
                if group.iter().any(|rec| {
                    rec.getReadBases().map(<[u8]>::len) != rec.getBaseQualities().map(<[u8]>::len)
                }) {
                    discarded += size;
                    continue;
                }
                let mut count = [0; 3];
                let mut first = [0; 3];
                for (i, rec) in group.iter().enumerate() {
                    let mut found = |j: usize| {
                        if count[j] == 0 {
                            first[j] = i;
                        }
                        count[j] += 1;
                    };
                    if !rec.getReadPairedFlag() {
                        found(2);
                    } else {
                        if rec.getFirstOfPairFlag()? {
                            found(0);
                        }
                        if rec.getSecondOfPairFlag()? {
                            found(1);
                        }
                    }
                }
                let [r1, r2, unpaired] = count;
                if r1 > 0 || r2 > 0 {
                    if r1 != 1 || r2 != 1 {
                        if self.keep_first && r1 >= 1 && r2 >= 1 {
                            discarded += size - 2;
                            group = vec![group[first[0]].clone(), group[first[1]].clone()];
                        } else {
                            discarded += size;
                            continue;
                        }
                    }
                } else if unpaired > 1 {
                    if self.keep_first {
                        discarded += size - 1;
                        group = vec![group.swap_remove(first[2])];
                    } else {
                        discarded += size;
                        continue;
                    }
                }
                for mut rec in group.drain(..) {
                    let format = rec
                        .getReadGroup()?
                        .and_then(SAMReadGroupRecord::getId)
                        .and_then(|id| formats.get(id));
                    if format.is_some_and(|f| *f != Format::Standard) {
                        let mut quals = rec.getBaseQualities().ok_or("null qualities")?.to_vec();
                        for q in &mut quals {
                            *q = q.wrapping_sub(
                                SolexaQualityConverter::ILLUMINA_TO_PHRED_SUBTRAHEND as u8,
                            );
                        }
                        rec.setBaseQualities(quals);
                    }
                    out.addAlignment(rec)?;
                }
            }
        }
        Ok((discarded, total))
    }
    fn fetchByReadName(iter: &mut Records<'_>, group: &mut Vec<SAMRecord>) -> NativeResult<()> {
        // Reuse small groups without retaining pathological duplicate runs.
        if group.capacity() > 8 {
            *group = Vec::new();
        } else {
            group.clear();
        }
        if let Some(record) = iter.next() {
            group.push(record?);
            while let Some(next) = iter.peek() {
                if let Ok(r) = next
                    && r.getReadName() != group[0].getReadName()
                {
                    break;
                }
                group.push(iter.next().expect("peeked record")?);
            }
        }
        Ok(())
    }
    fn overwriteSample(groups: &mut [SAMReadGroupRecord], sample: &str) {
        for g in groups {
            g.setSample(Some(sample));
        }
    }
    fn overwriteLibrary(groups: &mut [SAMReadGroupRecord], library: &str) {
        for g in groups {
            g.setLibrary(Some(library));
        }
    }
    pub fn readOutputMap(file: &Path) -> NativeResult<Outputs> {
        let parser = Parser::file(path(file)?)?;
        let it = parser.iterator()?;
        let mut items: Outputs = Vec::new();
        while it.hasNext()? {
            let row = it.next()?;
            let key = row.getField("READ_GROUP_ID")?.unwrap_or_default();
            let value = std::path::absolute(local_path(
                row.getField("OUTPUT")?.ok_or("OUTPUT is null")?,
            )?)?;
            if let Some((_, p)) = items.iter_mut().find(|(k, _)| k == key) {
                *p = value;
            } else {
                items.push((key.to_owned(), value));
            }
        }
        it.close();
        parser.close();
        Ok(reorder(items))
    }
    pub fn createOutputMapFromReadGroups(
        groups: &[SAMReadGroupRecord],
        dir: &Path,
        extension: &str,
    ) -> NativeResult<Outputs> {
        let mut outputs = Vec::new();
        for g in groups {
            let k = id(g)?;
            outputs.push((k.to_owned(), dir.join(format!("{k}{extension}"))));
        }
        Ok(reorder(outputs))
    }
    fn createHeaderMap(
        original: &SAMFileHeader,
        order: SortOrder,
        unmap: bool,
    ) -> NativeResult<Headers> {
        let mut items = Vec::new();
        for g in original.getReadGroups() {
            let mut h = Self::createOutHeader(original, order, unmap);
            h.addReadGroup(g.clone())?;
            items.push((id(g)?.to_owned(), Arc::new(h)));
        }
        Ok(reorder(items))
    }
    fn createOutHeader(original: &SAMFileHeader, order: SortOrder, unmap: bool) -> SAMFileHeader {
        let mut h = SAMFileHeader::new();
        h.setSortOrder(order);
        if !unmap {
            h.setSequenceDictionary(original.getSequenceDictionary().clone());
            h.setProgramRecords(original.getProgramRecords().iter().cloned());
        }
        h
    }
    fn createReadGroupFormatMap(&self, header: &SAMFileHeader) -> NativeResult<Formats> {
        let mut formats = HashMap::new();
        for rg in header.getReadGroups() {
            let mut reader = self.io.reader(path(&std::path::absolute(&self.input)?)?)?;
            let name = id(rg)?;
            let mut filtered =
                FilteringSamIterator::fromReader(reader.iterator()?, ReadGroupFilter(name), false)?;
            if filtered.hasNext() {
                let mut detector = Detector::new();
                for _ in 0..Detector::DEFAULT_MAX_RECORDS_TO_ITERATE {
                    if !filtered.hasNext() {
                        break;
                    }
                    let rec = filtered.nextOrError()?;
                    let original = if self.restore {
                        rec.getOriginalBaseQualities()?
                    } else {
                        None
                    };
                    let base = if original.is_none() {
                        rec.getBaseQualityString()?.unwrap_or_default()
                    } else {
                        String::new()
                    };
                    detector.addSamRecordWithOriginal(&Quality { base, original }, self.restore)?;
                }
                filtered.close();
                formats.insert(
                    name.to_owned(),
                    detector.generateBestGuess(FileContext::SAM, None)?,
                );
            }
            drop(filtered);
            reader.close()?;
        }
        Ok(formats)
    }
}
struct Quality {
    base: String,
    original: Option<Vec<u8>>,
}
impl SamQualityRecord for Quality {
    fn getBaseQualityString(&self) -> &str {
        &self.base
    }
    fn getOriginalBaseQualities(&self) -> Option<&[u8]> {
        self.original.as_deref()
    }
}
struct ReadGroupFilter<'a>(&'a str);
impl SamRecordFilter for ReadGroupFilter<'_> {
    fn filterOut(&mut self, rec: &SAMRecord) -> Result<bool, SAMRecordError> {
        let rg=rec.getReadGroup()?.ok_or_else(||SAMRecordError::NullPointer("Cannot invoke \"htsjdk.samtools.SAMReadGroupRecord.getId()\" because the return value of \"htsjdk.samtools.SAMRecord.getReadGroup()\" is null".into()))?;
        Ok(rg.getId() != Some(self.0))
    }
    fn filterOutPair(&mut self, _: &SAMRecord, _: &SAMRecord) -> Result<bool, SAMRecordError> {
        Err(SAMRecordError::UnsupportedOperation(
            "java.lang.UnsupportedOperationException".into(),
        ))
    }
}
struct RevertSamWriter {
    split: bool,
    writers: Vec<(String, Box<dyn SAMFileWriter>)>,
}
impl RevertSamWriter {
    fn new(
        split: bool,
        headers: &Headers,
        outputs: &Outputs,
        single: &Header,
        output: Option<&Path>,
        presorted: bool,
        io: &AlignmentIo,
    ) -> NativeResult<Self> {
        let mut writers = Vec::new();
        if split {
            for (k, p) in outputs {
                let Some((_, h)) = headers.iter().find(|(id, _)| id == k) else {
                    // The output stream is opened before the writer validates the header.
                    std::fs::File::create(p)?;
                    if p.extension()
                        .is_some_and(|ext| ext.eq_ignore_ascii_case("cram"))
                    {
                        return Err("java.lang.IllegalArgumentException: A valid SAMFileHeader is required for CRAM writers".into());
                    }
                    return Err("java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.SAMFileHeader.getSortOrder()\" because \"header\" is null".into());
                };
                writers.push((k.clone(), io.writer(h.clone(), presorted, path(p)?)?));
            }
            writers = reorder(writers);
        } else {
            writers.push((
                String::new(),
                io.writer(
                    single.clone(),
                    presorted,
                    path(output.ok_or("OUTPUT is null")?)?,
                )?,
            ));
        }
        Ok(Self { split, writers })
    }
    fn addAlignment(&mut self, rec: SAMRecord) -> NativeResult<()> {
        let k = if self.split { group(&rec)? } else { "" };
        let (_, writer) = self
            .writers
            .iter_mut()
            .find(|(key, _)| key == k)
            .ok_or("Writer is null")?;
        writer.addAlignment(rec)?;
        Ok(())
    }
    fn close(&mut self) -> NativeResult<()> {
        for (_, w) in &mut self.writers {
            w.close()?;
        }
        Ok(())
    }
}
type Compare = Box<dyn Fn(&SAMRecord, &SAMRecord) -> i32>;
type Sorter = SortingCollection<SAMRecord, BAMRecordCodec<'static>, Compare>;
type Records<'a> =
    Peekable<SortingCollectionIterator<'a, SAMRecord, BAMRecordCodec<'static>, Compare>>;
struct RevertSamSorter {
    split: bool,
    sorters: Vec<(String, Sorter)>,
    error: Rc<OnceCell<SAMRecordError>>,
}
impl RevertSamSorter {
    fn new(split: bool, headers: &Headers, single: Header, io: &AlignmentIo) -> NativeResult<Self> {
        let error = Rc::new(OnceCell::new());
        let mut sorters = Vec::new();
        let entries = if split {
            headers.clone()
        } else {
            vec![(String::new(), single)]
        };
        for (k, h) in entries {
            let fail = error.clone();
            let cmp = SAMRecordQueryNameComparator::new();
            let compare: Compare = Box::new(move |a, b| {
                // For unequal ASCII names, byte order has the same sign as Java UTF-16
                // order. The full comparator still handles ties, missing names and Unicode.
                if let (Some(left), Some(right)) = (a.getReadName(), b.getReadName())
                    && left.is_ascii()
                    && right.is_ascii()
                {
                    let order = left.cmp(right);
                    if !order.is_eq() {
                        return order as i32;
                    }
                }
                cmp.compare(a, b).unwrap_or_else(|e| {
                    let _ = fail.set(e);
                    0
                })
            });
            let d = io.tmp.clone().unwrap_or_else(std::env::temp_dir);
            let col = SortingCollection::newInstanceFromPaths(
                BAMRecordCodec::new(h),
                compare,
                io.max_records.unwrap_or(500000),
                [d],
            )?;
            sorters.push((k, col));
        }
        Ok(Self {
            split,
            sorters: reorder(sorters),
            error,
        })
    }
    fn add(&mut self, rec: SAMRecord) -> NativeResult<()> {
        let k = if self.split { group(&rec)? } else { "" };
        let (_, sorter) = self
            .sorters
            .iter_mut()
            .find(|(key, _)| key == k)
            .ok_or("Sorter is null")?;
        sorter.add(rec)?;
        if let Some(e) = self.error.get() {
            return Err(e.clone().into());
        }
        Ok(())
    }
    fn iterators(&mut self) -> NativeResult<Vec<Records<'_>>> {
        let mut iters = Vec::new();
        for (_, s) in &mut self.sorters {
            iters.push(s.iterator()?.peekable());
            if let Some(e) = self.error.get() {
                return Err(e.clone().into());
            }
        }
        Ok(iters)
    }
}
impl Drop for RevertSamSorter {
    fn drop(&mut self) {
        for (_, s) in &mut self.sorters {
            s.cleanup();
        }
    }
}
pub struct ValidationUtil;
impl ValidationUtil {
    fn validateSanitizeSortOrder(sanitizing: bool, order: SortOrder, errors: &mut Vec<String>) {
        if sanitizing && order != SortOrder::queryname {
            errors.push(
                "SORT_ORDER must be queryname when sanitization is enabled with SANITIZE=true."
                    .to_owned(),
            );
        }
    }
    fn validateOutputParams(
        split: bool,
        output: Option<&Path>,
        map: Option<&Path>,
        errors: &mut Vec<String>,
    ) -> NativeResult<()> {
        if split {
            Self::validateOutputParamsByReadGroup(output, map, errors)?;
        } else {
            Self::validateOutputParamsNotByReadGroup(output, map, errors);
        }
        Ok(())
    }
    fn validateOutputParamsByReadGroup(
        output: Option<&Path>,
        map: Option<&Path>,
        errors: &mut Vec<String>,
    ) -> NativeResult<()> {
        if let Some(p) = output {
            if !p.is_dir() {
                errors.push(format!("When OUTPUT_BY_READGROUP=true and OUTPUT is provided, it must be a directory: {}",p.display()));
            }
            return Ok(());
        }
        let Some(file) = map else {
            errors.push(
                "Must provide either OUTPUT or OUTPUT_MAP when OUTPUT_BY_READGROUP=true."
                    .to_owned(),
            );
            return Ok(());
        };
        if std::fs::File::open(file).is_err() {
            errors.push(format!("Cannot read OUTPUT_MAP {}", file.display()));
            return Ok(());
        }
        let p = Parser::file(path(file)?)?;
        if !Self::isOutputMapHeaderValid(&p.columnLabelsList()) {
            errors.push(format!("Invalid header: {}. Must be a tab-separated file with READ_GROUP_ID as first column and OUTPUT as second column.",file.display()));
        }
        p.close();
        Ok(())
    }
    fn validateOutputParamsNotByReadGroup(
        output: Option<&Path>,
        map: Option<&Path>,
        errors: &mut Vec<String>,
    ) {
        if map.is_some() {
            errors.push(
                "Cannot provide OUTPUT_MAP when OUTPUT_BY_READGROUP=false. Provide OUTPUT instead."
                    .to_owned(),
            );
        }
        let Some(p) = output else {
            errors.push("OUTPUT is required when OUTPUT_BY_READGROUP=false".to_owned());
            return;
        };
        if p.is_dir() {
            errors.push(format!(
                "OUTPUT {} should not be a directory when OUTPUT_BY_READGROUP=false",
                p.display()
            ));
        }
    }
    fn validateHeaderOverrides(
        h: &SAMFileHeader,
        sample: Option<&str>,
        library: Option<&str>,
    ) -> NativeResult<()> {
        if sample.is_none() && library.is_none() {
            return Ok(());
        }
        let groups = h.getReadGroups();
        let mut same_sample = true;
        let mut same_library = true;
        for g in groups.iter().skip(1) {
            let s=groups[0].getSample().ok_or("java.lang.NullPointerException: Cannot invoke \"String.equals(Object)\" because the return value of \"htsjdk.samtools.SAMReadGroupRecord.getSample()\" is null")?;
            same_sample &= Some(s) == g.getSample();
            let l=groups[0].getLibrary().ok_or("java.lang.NullPointerException: Cannot invoke \"String.equals(Object)\" because the return value of \"htsjdk.samtools.SAMReadGroupRecord.getLibrary()\" is null")?;
            same_library &= Some(l) == g.getLibrary();
        }
        if sample.is_some() && !same_sample {
            return Err("picard.PicardException: Read groups have multiple values for sample.  A value for SAMPLE_ALIAS cannot be supplied.".into());
        }
        if library.is_some() && !same_library {
            return Err("picard.PicardException: Read groups have multiple values for library name.  A value for library name cannot be supplied.".into());
        }
        Ok(())
    }
    fn assertWritable(p: &Path, split: bool) -> NativeResult<()> {
        if split {
            IOUtil::assertDirectoryIsWritable(p)?;
        } else {
            IOUtil::assertFileIsWritable(p)?;
        }
        Ok(())
    }
    fn assertAllReadGroupsMapped(map: &Outputs, groups: &[SAMReadGroupRecord]) -> NativeResult<()> {
        for rg in groups {
            let k = id(rg)?;
            if !map.iter().any(|(n, _)| n == k) {
                let txt = map
                    .iter()
                    .map(|(n, p)| format!("{n}={}", p.display()))
                    .collect::<Vec<_>>()
                    .join(", ");
                return Err(format!(
                    "picard.PicardException: Read group id {k} not found in OUTPUT_MAP {{{txt}}}"
                )
                .into());
            }
        }
        Ok(())
    }
    fn isOutputMapHeaderValid(labels: &[Option<String>]) -> bool {
        labels.len() >= 2
            && labels[0].as_deref() == Some("READ_GROUP_ID")
            && labels[1].as_deref() == Some("OUTPUT")
    }
}
