//! Port of picard/sam/RevertSam.java (owner: T21).
#![allow(non_snake_case)]
use crate::{
    helpers::{
        exceptions::{self, Outcome},
        hts_records::AlignmentIo,
        lifecycle::log,
        progress::{RecordForms, progress_logger},
    },
    picard::{
        cmdline::command_line_program::{NativeResult, OutputFiles, local_path},
        util::{
            graph_utils::map_order, tabbed_input_parser::TabbedInputParser,
            tabbed_text_file_with_header_parser::TabbedTextFileWithHeaderParser as Parser,
        },
    },
};
use ruhtsjdk::htsjdk::samtools::{
    BAMRecordCodec, SAMFileHeader, SAMFileWriter, SAMReadGroupRecord, SAMRecord,
    SAMRecordComparator, SAMRecordError, SAMRecordQueryNameComparator, SAMTag, SAMUtils,
    SAMUtilsError, SamReader, SamReaderType, SortOrder,
    filter::{FilteringSamIterator, SamRecordFilter},
    util::{
        FastqQualityFormat as Format, FileContext, IOUtil, Log, LogLevel,
        QualityEncodingDetector as Detector, SamQualityRecord, SolexaQualityConverter,
        SortingCollection, SortingCollectionIterator,
    },
};
use rupicard_jdk::java::text::decimal_format::{self, with_pattern};
use std::{
    cell::{Cell, RefCell},
    collections::HashMap,
    iter::Peekable,
    path::{Path, PathBuf},
    rc::Rc,
    sync::{Arc, OnceLock},
};
type Header = Arc<SAMFileHeader>;
type Outputs = Vec<(String, PathBuf)>;
type Headers = Vec<(String, Header)>;
/// The quality formats by read group.
struct Formats {
    found: HashMap<String, Format>,
    /// Picard's keys, if a record can miss its own. SAMPLE_ALIAS and LIBRARY_NAME change the read
    /// groups of the header, which are the keys. The records of a CRAM file have a header of their
    /// own with the old ones, unless they come back from a temporary file.
    keys: Vec<SAMReadGroupRecord>,
    warned: Cell<bool>,
}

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
    pub file_type: Option<FileType>,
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
/// Picard gives the parser a stream, so that its messages don't name the file.
fn open_map(file: &Path, failure: &str) -> Outcome<Parser> {
    let input = std::fs::File::open(file).map_err(|e| {
        let cause = exceptions::nio_file(&file.to_string_lossy(), &e);
        exceptions::caused(exceptions::picard_error(failure), cause)
    })?;
    let parser = TabbedInputParser::streams(false, vec![Box::new(input)]);
    let parser = parser.map_err(|e| e.exception())?;
    Ok(Parser::new(parser)?)
}
fn path(p: &Path) -> NativeResult<&str> {
    p.to_str().ok_or_else(|| "Invalid file name".into())
}
fn id(g: &SAMReadGroupRecord) -> NativeResult<&str> {
    g.getId().ok_or_else(|| "Missing read group ID".into())
}
fn group(r: &SAMRecord) -> NativeResult<&str> {
    id(r.getReadGroup()?.ok_or_else(|| exceptions::error("java.lang.NullPointerException", "Cannot invoke \"htsjdk.samtools.SAMReadGroupRecord.getId()\" because the return value of \"htsjdk.samtools.SAMRecord.getReadGroup()\" is null"))?)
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
        SAMUtils::phredToFastq(rec.tryGetBaseQualities()?)?.unwrap_or_else(|| "null".into());
    quality.push_str(&quals);
    rec.setBaseQualities(SAMUtils::fastqToPhred(quality.as_str())?);
    rec.setAttribute("XB", None)?;
    rec.setAttribute("XQ", None)?;
    Ok(())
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
        IOUtil::assertFileIsReadable(&self.input)?;
        if let Some(p) = &self.output {
            ValidationUtil::assertWritable(p, self.split)?;
            self.io.refuse_input([&self.input], p)?;
        }
        self.io.assert_local_reference()?;
        let mut reader = self.io.reader(path(&IOUtil::absolutePath(&self.input)?)?)?;
        let input_type = reader.r#type()?;
        let mut original = reader
            .getFileHeader()
            .ok_or("Missing SAM header")?
            .duplicate();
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
            single
                .addReadGroup(rg.clone())
                .map_err(exceptions::illegal_argument)?;
        }
        let single = Arc::new(single);
        let (outputs, headers) = if self.split {
            let groups = original.getReadGroups();
            if groups.is_empty() {
                return Err(exceptions::error(
                    "picard.PicardException",
                    format!("{} does not contain Read Groups", self.input.display()),
                )
                .into());
            }
            let null = || {
                let class = "picard.sam.RevertSam$FileType";
                exceptions::null(format!(
                    r#"Cannot invoke "{class}.toString()" because "this.OUTPUT_BY_READGROUP_FILE_FORMAT" is null"#
                ))
            };
            let ext = self
                .file_type
                .as_ref()
                .ok_or_else(null)?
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
            for (_, output) in &outputs {
                self.io.refuse_input([&self.input], output)?;
            }
            (
                outputs,
                Self::createHeaderMap(&original, self.order, self.unmap)?,
            )
        } else {
            (Vec::new(), Vec::new())
        };
        if self.clips && !self.unmap {
            return Err(exceptions::error("picard.PicardException", "Cannot revert sam file when RESTORE_HARDCLIPS is true and REMOVE_ALIGNMENT_INFORMATION is false.").into());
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
        let mut progress = progress_logger("RevertSam", 1_000_000, "Reverted", "records");
        for item in reader.iterator()? {
            let mut rec = item?;
            if rec.isSecondaryOrSupplementary() {
                continue;
            }
            progress.record(&rec)?;
            self.revertSamRecord(&mut rec, clear.as_deref())?;
            if let Some(sorter) = &mut sorter {
                sorter.add(rec)?;
            } else {
                out.addAlignment(rec)?;
            }
        }
        reader.close()?;
        if let Some(mut sorter) = sorter {
            let found = self.createReadGroupFormatMap(&original)?;
            if found.values().any(|&v| v == Format::Solexa) {
                log("RevertSam")
                    .error(["No quality score encoding conversion implemented for Solexa"]);
                return Ok(-1);
            }
            let renamed = self.sample.is_some() || self.library.is_some();
            let formats = Formats {
                found,
                keys: match input_type {
                    SamReaderType::CRAM_TYPE if renamed => original.getReadGroups().to_vec(),
                    _ => Vec::new(),
                },
                warned: Cell::new(false),
            };
            let (discarded, total) = self.sanitize(&formats, &mut sorter, &mut out)?;
            out.close()?;
            let rate = discarded as f64 / total as f64;
            let format = with_pattern("0.000%");
            let percentage = |rate| decimal_format::format(&format, rate);
            log("RevertSam").infoLazy(|| {
                format!(
                    "Discarded {discarded} out of {total} ({}) reads in order to sanitize output.",
                    percentage(rate)
                )
            });
            if rate > self.max_discard {
                return Err(exceptions::error(
                    "picard.PicardException",
                    format!(
                        "Discarded {} which is above MAX_DISCARD_FRACTION of {}",
                        percentage(rate),
                        percentage(self.max_discard)
                    ),
                )
                .into());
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
    // Equivalence: EQP-CLEAR-ATTRIBUTES
    pub fn revertSamRecord(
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
                let log = log("RevertSam");
                let name = rec.tryGetReadName()?.unwrap_or("null");
                log.warnLazy(|| format!("Problem with tag XB or XQ, in read {name}"));
                self.warnings += 1;
                if self.warnings == 100 {
                    log.warn(["No more such warnings will be issued, even if problem persists."]);
                }
            }
        }
        if let Some(clear) = clear {
            // See EQP-CLEAR-ATTRIBUTES.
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
        let log = log("RevertSam");
        let mut progress = progress_logger("RevertSam", 1_000_000, "Sanitized", "records");
        let mut discarded = 0i64;
        let mut warned = false;
        for mut iter in sorter.iterators()? {
            let mut group = Vec::new();
            while iter.peek().is_some() {
                Self::fetchByReadName(&mut iter, &mut group)?;
                let size = group.len() as i64;
                total += size;
                let mut mismatching = None;
                for rec in &group {
                    let bases = rec.tryGetReadBases()?.map(<[u8]>::len);
                    if bases != rec.tryGetBaseQualities()?.map(<[u8]>::len) {
                        mismatching = Some(rec.tryGetReadName()?.unwrap_or("null"));
                        break;
                    }
                }
                if let Some(name) = mismatching {
                    log.debugLazy(|| {
                        format!(
                            "Discarding {size} reads with name {name} for mismatching bases and quals length."
                        )
                    });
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
                            let [r1, r2, _] = first;
                            if r1 == r2 {
                                Self::warnAboutTwice(formats, &group[r1], &mut warned)?;
                                // Picard's list has the same object twice. The second time, its
                                // qualities have been changed already.
                                let twice = Rc::new(RefCell::new(group.swap_remove(r1)));
                                for _ in 0..2 {
                                    Self::toStandardQualities(formats, &mut twice.borrow_mut())?;
                                    out.addAlignmentShared(&twice)?;
                                    progress.record(&twice.borrow())?;
                                }
                                continue;
                            }
                            group = vec![group[r1].clone(), group[r2].clone()];
                        } else {
                            let name = group[0].tryGetReadName()?.unwrap_or("null");
                            log.debugLazy(|| {
                                format!(
                                    "Discarding {size} reads with name {name} because  we found {r1} R1s {r2} R2s and {unpaired} unpaired reads."
                                )
                            });
                            discarded += size;
                            continue;
                        }
                    }
                } else if unpaired > 1 {
                    if self.keep_first {
                        discarded += size - 1;
                        group = vec![group.swap_remove(first[2])];
                    } else {
                        let name = group[0].tryGetReadName()?.unwrap_or("null");
                        log.debugLazy(|| {
                            format!(
                                "Discarding {size} reads with name {name} because we found {unpaired} unpaired reads."
                            )
                        });
                        discarded += size;
                        continue;
                    }
                }
                for mut rec in group.drain(..) {
                    Self::toStandardQualities(formats, &mut rec)?;
                    progress.addAndRecord(rec, |rec| out.addAlignment(rec))?;
                }
            }
        }
        Ok((discarded, total))
    }
    /// Not in Picard: tell once that the output has wrong qualities.
    fn warnAboutTwice(formats: &Formats, rec: &SAMRecord, warned: &mut bool) -> NativeResult<()> {
        if !*warned && Self::isShifted(formats, rec)? {
            *warned = true;
            log("RevertSam").warn([format!(
                "Read {} is both first and second of its pair, beside another record. As in Picard, it is written twice and its qualities are converted to standard ones twice, which makes them wrong. No more such warnings will be issued.",
                rec.tryGetReadName()?.unwrap_or("null")
            )]);
        }
        Ok(())
    }
    fn isShifted(formats: &Formats, rec: &SAMRecord) -> NativeResult<bool> {
        let Some(group) = rec.getReadGroup()? else {
            return Ok(false);
        };
        let format = group.getId().and_then(|id| formats.found.get(id));
        if format.is_none_or(|format| *format == Format::Standard) {
            return Ok(false);
        }
        if formats.keys.is_empty() || formats.keys.contains(group) {
            return Ok(true);
        }
        if !formats.warned.replace(true) {
            log("RevertSam").warn(["As in Picard, the qualities of records from a CRAM file are not converted to standard ones if SAMPLE_ALIAS or LIBRARY_NAME changes their read group. They are written as they are. Revert a BAM or SAM copy of the file to have them converted."]);
        }
        Ok(false)
    }
    fn toStandardQualities(formats: &Formats, rec: &mut SAMRecord) -> NativeResult<()> {
        if Self::isShifted(formats, rec)? {
            let mut quals = rec.tryGetBaseQualities()?.ok_or("null qualities")?.to_vec();
            for q in &mut quals {
                *q = q.wrapping_sub(SolexaQualityConverter::ILLUMINA_TO_PHRED_SUBTRAHEND as u8);
            }
            rec.setBaseQualities(quals);
        }
        Ok(())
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
                    && r.tryGetReadName()? != group[0].tryGetReadName()?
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
        let parser = open_map(file, "Encountered an error while creating an output map")?;
        let it = parser.iterator()?;
        let mut items: Outputs = Vec::new();
        while it.hasNext()? {
            let row = it.next()?;
            let key = row.getField("READ_GROUP_ID")?.unwrap_or_default();
            let value = IOUtil::absolutePath(local_path(
                row.getField("OUTPUT")?
                    .ok_or_else(|| exceptions::illegal_argument("object cannot be null."))?,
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
            h.addReadGroup(g.clone())
                .map_err(exceptions::illegal_argument)?;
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
    fn createReadGroupFormatMap(
        &self,
        header: &SAMFileHeader,
    ) -> NativeResult<HashMap<String, Format>> {
        let mut formats = HashMap::new();
        let log = log("RevertSam");
        for rg in header.getReadGroups() {
            let mut reader = self.io.reader(path(&IOUtil::absolutePath(&self.input)?)?)?;
            let name = id(rg)?;
            let mut filtered =
                FilteringSamIterator::fromReader(reader.iterator()?, ReadGroupFilter(name), false)?;
            if filtered.hasNext() {
                let mut detector = Detector::new();
                let mut count = 0;
                while filtered.hasNext() {
                    // As in Java, the record behind the limit counts.
                    count += 1;
                    if count > Detector::DEFAULT_MAX_RECORDS_TO_ITERATE {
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
                crate::helpers::lifecycle::log("QualityEncodingDetector")
                    .debugLazy(|| format!("Read {count} records."));
                formats.insert(
                    name.to_owned(),
                    detector.generateBestGuess(FileContext::SAM, None)?,
                );
            } else {
                log.warnLazy(|| format!("Skipping read group {name} with no reads"));
            }
            drop(filtered);
            reader.close()?;
        }
        if Log::isEnabled(LogLevel::INFO) {
            // SAMReadGroupRecord.hashCode delegates to the read group ID.
            let ids = header
                .getReadGroups()
                .iter()
                .filter_map(|g| g.getId())
                .filter(|name| formats.contains_key(*name))
                .map(str::to_owned)
                .collect::<Vec<_>>();
            for i in map_order(&ids) {
                let name = &ids[i];
                log.infoLazy(|| format!("Detected quality format for {name}: {}", formats[name]));
            }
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
    /// Two of the writers have one file.
    shared: bool,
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
        let mut files = OutputFiles::default();
        if split {
            for (k, p) in outputs {
                let Some((_, h)) = headers.iter().find(|(id, _)| id == k) else {
                    // The output stream is opened before the writer validates the header.
                    std::fs::File::create(p)?;
                    if p.extension()
                        .is_some_and(|ext| ext.eq_ignore_ascii_case("cram"))
                    {
                        return Err(exceptions::error(
                            "java.lang.IllegalArgumentException",
                            "A valid SAMFileHeader is required for CRAM writers",
                        )
                        .into());
                    }
                    return Err(exceptions::error("java.lang.NullPointerException", "Cannot invoke \"htsjdk.samtools.SAMFileHeader.getSortOrder()\" because \"header\" is null").into());
                };
                files.add(p);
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
        Ok(Self {
            split,
            shared: files.is_shared(),
            writers,
        })
    }
    fn writer(&mut self, rec: &SAMRecord) -> NativeResult<&mut dyn SAMFileWriter> {
        let k = if self.split { group(rec)? } else { "" };
        let mut writers = self.writers.iter_mut();
        let (_, writer) = writers.find(|(key, _)| key == k).ok_or("Writer is null")?;
        Ok(writer.as_mut())
    }
    fn addAlignment(&mut self, rec: SAMRecord) -> NativeResult<()> {
        let shared = self.shared;
        let writer = self.writer(&rec)?;
        writer.addAlignment(rec)?;
        if shared {
            writer.settle()?;
        }
        Ok(())
    }
    /// A record that the caller changes and adds again.
    fn addAlignmentShared(&mut self, rec: &Rc<RefCell<SAMRecord>>) -> NativeResult<()> {
        let shared = self.shared;
        let writer = self.writer(&rec.borrow())?;
        writer.addAlignmentShared(rec)?;
        if shared {
            writer.settle()?;
        }
        Ok(())
    }
    fn close(&mut self) -> NativeResult<()> {
        for (_, w) in &mut self.writers {
            w.close()?;
        }
        Ok(())
    }
}
type Compare = Box<dyn Fn(&SAMRecord, &SAMRecord) -> i32 + Send + Sync>;
type Sorter = SortingCollection<SAMRecord, BAMRecordCodec<'static>, Compare>;
type Records<'a> =
    Peekable<SortingCollectionIterator<'a, SAMRecord, BAMRecordCodec<'static>, Compare>>;
struct RevertSamSorter {
    split: bool,
    sorters: Vec<(String, Sorter)>,
    error: Arc<OnceLock<SAMRecordError>>,
}
impl RevertSamSorter {
    // Equivalence: EQP-SORT-USERS
    fn new(split: bool, headers: &Headers, single: Header, io: &AlignmentIo) -> NativeResult<Self> {
        let error = Arc::new(OnceLock::new());
        let mut sorters = Vec::new();
        let entries = if split {
            headers.clone()
        } else {
            vec![(String::new(), single)]
        };
        for (k, h) in entries {
            let fail = error.clone();
            let cmp = SAMRecordQueryNameComparator::new();
            #[expect(
                clippy::disallowed_methods,
                reason = "`compare` reports a name that cannot be read"
            )]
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
            let mut col = SortingCollection::newInstanceFromPaths(
                BAMRecordCodec::new(h),
                compare,
                io.max_records.unwrap_or(500000),
                [d],
            )?;
            col.use_query_name_run_order();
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
        let p = open_map(
            file,
            "Encountered an exception while parsing the output map",
        )?;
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
            let s=groups[0].getSample().ok_or_else(|| exceptions::error("java.lang.NullPointerException", "Cannot invoke \"String.equals(Object)\" because the return value of \"htsjdk.samtools.SAMReadGroupRecord.getSample()\" is null"))?;
            same_sample &= Some(s) == g.getSample();
            let l=groups[0].getLibrary().ok_or_else(|| exceptions::error("java.lang.NullPointerException", "Cannot invoke \"String.equals(Object)\" because the return value of \"htsjdk.samtools.SAMReadGroupRecord.getLibrary()\" is null"))?;
            same_library &= Some(l) == g.getLibrary();
        }
        if sample.is_some() && !same_sample {
            return Err(exceptions::error("picard.PicardException", "Read groups have multiple values for sample.  A value for SAMPLE_ALIAS cannot be supplied.").into());
        }
        if library.is_some() && !same_library {
            return Err(exceptions::error("picard.PicardException", "Read groups have multiple values for library name.  A value for library name cannot be supplied.").into());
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
            // An empty cell is no name: Java has null for it.
            if k.is_empty() || !map.iter().any(|(n, _)| n == k) {
                let name = |n: &str| if n.is_empty() { "null" } else { n }.to_owned();
                let txt = map
                    .iter()
                    .map(|(n, p)| format!("{}={}", name(n), p.display()))
                    .collect::<Vec<_>>()
                    .join(", ");
                return Err(exceptions::error(
                    "picard.PicardException",
                    format!("Read group id {k} not found in OUTPUT_MAP {{{txt}}}"),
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

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::samtools::{
        InputResource, SAMFileHeader, SamInputResource, SamReaderFactory, ValidationStringency,
        util::BlockCompressedOutputStream,
    };
    use std::io::{Cursor, Write};

    #[test]
    fn a_bad_output_map_fails_without_the_name_of_the_file() {
        let name = format!("rupicard-output-map-{}", std::process::id());
        let path = std::env::temp_dir().join(name);
        std::fs::write(&path, "").unwrap();
        let read = || RevertSam::readOutputMap(&path).err().unwrap();
        let expected =
            "picard.PicardException: No header line found in file (file name unavailable)";
        assert_eq!(crate::helpers::uncaught::describe(&*read()), expected);
        std::fs::write(&path, "READ_GROUP_ID\tOUTPUT\na\n").unwrap();
        let expected = "java.lang.IllegalArgumentException: object cannot be null.";
        assert_eq!(crate::helpers::uncaught::describe(&*read()), expected);
        std::fs::write(&path, "READ_GROUP_ID\tOUTPUT\n\t/b.bam\n").unwrap();
        let map = RevertSam::readOutputMap(&path).unwrap();
        let groups = [SAMReadGroupRecord::new("a")];
        let error = ValidationUtil::assertAllReadGroupsMapped(&map, &groups).unwrap_err();
        let expected =
            "picard.PicardException: Read group id a not found in OUTPUT_MAP {null=/b.bam}";
        assert_eq!(crate::helpers::uncaught::describe(&*error), expected);
        std::fs::remove_file(&path).unwrap();
        let expected = format!(
            "picard.PicardException: Encountered an error while creating an output map\n\
             Caused by: java.nio.file.NoSuchFileException: {}",
            path.display()
        );
        assert_eq!(crate::helpers::uncaught::describe(&*read()), expected);
    }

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
        fn bytes(&mut self, from: &[u8], length: usize) -> Vec<u8> {
            (0..length).map(|_| self.pick(from)).collect()
        }

        /// A tag as in a BAM file, sometimes damaged
        fn tag(&mut self, bases: usize) -> Vec<u8> {
            let key = self.pick(&[
                b"NM", b"UQ", b"PG", b"MD", b"MQ", b"SA", b"MC", b"AS", b"XB", b"XQ", b"OQ", b"RG",
                b"E2", b"U2", b"SQ", b"CG", b"X0", b"zz",
            ]);
            let mut tag = key.to_vec();
            let kind = match key {
                b"XB" | b"XQ" | b"OQ" | b"MD" | b"MC" if self.below(12) > 0 => b'Z',
                _ => self.pick(b"AcCsSiIfZHB"),
            };
            tag.push(kind);
            match kind {
                b'A' | b'c' | b'C' => tag.push(self.below(256) as u8),
                // Java writes a small number in a smaller type, once the tags have been decoded.
                b's' | b'S' => {
                    let limit = self.pick(&[100, 1 << 16]);
                    tag.extend((self.below(limit) as u16).to_le_bytes());
                }
                b'i' | b'I' | b'f' => {
                    let limit = self.pick(&[100, 40_000, 1 << 32]);
                    tag.extend((self.below(limit) as u32).to_le_bytes());
                }
                b'B' => {
                    let kind = self.pick(b"cCsSiIf");
                    let width =
                        [1, 1, 2, 2, 4, 4, 4][b"cCsSiIf".iter().position(|&k| k == kind).unwrap()];
                    let count = self.below(4);
                    tag.push(kind);
                    tag.extend((count as i32).to_le_bytes());
                    tag.extend((0..count * width).map(|i| i as u8));
                }
                _ => {
                    let length = if self.below(2) == 0 {
                        bases
                    } else {
                        self.below(9)
                    };
                    tag.extend(match key {
                        b"XB" | b"E2" | b"SQ" => self.bytes(b"ACGTN", length),
                        b"XQ" | b"OQ" | b"U2" => self.bytes(b"!#5I~", length),
                        _ => self.bytes(b"0123456789ABCDEF", length & !1),
                    });
                    tag.push(0);
                }
            }
            match self.below(60) {
                0 => tag[2] = b'?',
                1 => tag.truncate(tag.len() - 1),
                2 if kind == b'B' => tag[4..8].copy_from_slice(&(-1_i32).to_le_bytes()),
                _ => {}
            }
            tag
        }

        fn frame(&mut self) -> Vec<u8> {
            let bases = self.below(12);
            let cigar = if bases == 0 {
                vec![]
            } else {
                vec![(bases as u32) << 4]
            };
            let mut frame = Vec::new();
            frame.extend(
                [0, 5, 0x0014_0000 | 2 | 0x1249 << 16]
                    .iter()
                    .flat_map(|n: &u32| n.to_le_bytes()),
            );
            frame.extend((cigar.len() as u16).to_le_bytes());
            let flags = [0x41_u16, 0x10, 0x410, 0x4, 0x10 | 0x80 | 1 | 2];
            frame.extend(self.pick(&flags).to_le_bytes());
            frame.extend([bases as u32, 0, 9, 0].iter().flat_map(|n| n.to_le_bytes()));
            frame.extend(b"r\0");
            frame.extend(cigar.iter().flat_map(|n| n.to_le_bytes()));
            let codes = [0x11, 0x24, 0x88, 0x4f];
            frame.extend(self.bytes(&codes, bases.div_ceil(2)));
            frame.extend(self.bytes(&[0, 2, 20, 40], bases));
            for _ in 0..self.pick(&[0, 1, 2, 3, 6, 10]) {
                frame.extend(self.tag(bases));
            }
            frame
        }
    }

    /// The record as the command reads it: its tags are not decoded yet. None if it is refused.
    fn read(frame: &[u8], policy: ValidationStringency) -> Option<SAMRecord> {
        let mut bam = Vec::new();
        let mut out = BlockCompressedOutputStream::withCompressionLevel(&mut bam, None, 1).unwrap();
        let text = "@HD\tVN:1.6\n@SQ\tSN:c\tLN:99\n@RG\tID:0\tSM:s\n";
        out.write_all(b"BAM\x01").unwrap();
        out.write_all(&(text.len() as i32).to_le_bytes()).unwrap();
        out.write_all(text.as_bytes()).unwrap();
        out.write_all(b"\x01\0\0\0\x02\0\0\0c\0\x63\0\0\0").unwrap();
        out.write_all(&(frame.len() as i32).to_le_bytes()).unwrap();
        out.write_all(frame).unwrap();
        out.close().unwrap();
        drop(out);
        let mut factory = SamReaderFactory::makeDefault();
        factory.setValidationStringency(policy);
        let input = InputResource::ownedInputStream(Cursor::new(bam), "memory");
        let mut reader = factory.openResource(SamInputResource::new(input)).unwrap();
        let record = reader.iterator().ok()?.next()?;
        record.ok()
    }

    fn output(record: &SAMRecord) -> (Result<Vec<u8>, String>, Result<String, String>) {
        let mut bytes = Vec::new();
        let mut codec = BAMRecordCodec::new(None::<Arc<SAMFileHeader>>);
        let bam = codec.encodeTo(&mut record.clone(), &mut bytes);
        let sam = record.clone().getSAMString().map(|text| text.to_string());
        (
            bam.map(|()| bytes).map_err(|e| e.to_string()),
            sam.map_err(|e| e.to_string()),
        )
    }

    #[test]
    fn tags_are_cleared_like_by_the_loop_over_their_names() {
        use ValidationStringency::{LENIENT, SILENT};
        let mut random = Random(1);
        let (mut present, mut absent, mut failed, mut later) = (0, 0, 0, 0);
        for round in 0..50 {
            let policy = random.pick(&[SILENT, LENIENT]);
            let names = [
                "NM",
                "UQ",
                "PG",
                "MD",
                "MQ",
                "SA",
                "MC",
                "AS",
                "XB",
                "OQ",
                "RG",
                "E2",
                "X0",
                "zz",
                "NM",
                "no",
                "\u{e9}\u{100}",
            ];
            let count = random.pick(&[0, 1, 2, 3, 8]);
            let clear: Vec<_> = (0..count).map(|_| random.pick(&names).to_owned()).collect();
            let clear = match random.below(4) {
                0 => RevertSam::CLEAR
                    .iter()
                    .map(|&name| name.to_owned())
                    .collect(),
                _ => clear,
            };
            let keys: Result<Vec<_>, _> = clear
                .iter()
                .map(|name| SAMTag::makeBinaryTag(name))
                .collect();
            let keys = keys.unwrap();
            let mut tool = RevertSam {
                input: PathBuf::new(),
                output: None,
                output_map: None,
                split: false,
                clips: random.below(3) == 0,
                file_type: None,
                order: SortOrder::queryname,
                restore: random.below(2) == 0,
                dedup: true,
                unmap: random.below(8) > 0,
                clear: &clear,
                reverse: RevertSam::REVERSE.to_vec(),
                complement: RevertSam::COMPLEMENT.to_vec(),
                sanitizing: false,
                max_discard: 0.0,
                keep_first: false,
                sample: None,
                library: None,
                io: AlignmentIo::default(),
                warnings: 100,
            };
            for frame in (0..8).map(|_| random.frame()).collect::<Vec<_>>() {
                // A clone would share the qualities, which are reversed in place.
                let Some([mut fast, mut plain]) = read(&frame, policy)
                    .zip(read(&frame, policy))
                    .map(<[_; 2]>::from)
                else {
                    continue;
                };
                let results = [
                    tool.revertSamRecord(&mut fast, Some(&keys)),
                    tool.revertSamRecord(&mut plain, None),
                ];
                let [found, expected] = results.map(|result| result.map_err(|e| e.to_string()));
                let what = format!(
                    "round {round}, {clear:?}, {:?}",
                    String::from_utf8_lossy(&frame)
                );
                assert_eq!(found, expected, "{what}");
                assert_eq!(output(&fast), output(&plain), "{what}");
                failed += usize::from(found.is_err());
                if tool.unmap && found.is_ok() && !clear.is_empty() {
                    let has = |name: &String| frame.windows(2).any(|tag| tag == name.as_bytes());
                    present += usize::from(clear.iter().any(has));
                    absent += usize::from(!clear.iter().any(has));
                    later += usize::from(!has(&clear[0]) && clear.iter().any(has));
                }
            }
        }
        let counts = [present, absent, later, failed];
        assert!(counts.iter().all(|&n| n > 10), "{counts:?}");
    }
}
