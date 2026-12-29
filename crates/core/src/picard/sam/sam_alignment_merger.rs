//! Merge the supplied SAM/BAM/CRAM streams with their original unmapped records.
// Copyright (c) 2009 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]
use super::{
    abstract_alignment_merger::{
        AbstractAlignmentMerger, AlignmentProvider, UnmappingReadStrategy, argument, picard,
    },
    hits_for_insert::{HitsForInsert, failure, state},
    merge_bam_alignment::MergeBamAlignment,
    primary_alignment_selection_strategy::PrimaryAlignmentSelectionStrategy,
};
use crate::{
    helpers::{
        exceptions,
        hts_records::AlignmentIo,
        hts_records3::{QuerySorter, RecordStream},
        lifecycle::log,
        uncaught::message,
    },
    picard::cmdline::command_line_program::NativeResult,
};
use ruhtsjdk::htsjdk::{
    samtools::{
        CigarOperator as Op, MergingSamRecordIterator, SAMFileHeader, SAMProgramRecord,
        SAMRecord as Read, SAMSequenceDictionary as Dictionary, SamFileHeaderMerger, SamReader,
        SortOrder,
        filter::{OverclippedReadFilter, SamRecordFilter},
        util::IOUtil,
    },
    variant::utils::SAMSequenceDictionaryExtractor,
};
use std::{cell::RefCell, sync::Arc};

const CLASS: &str = "SamAlignmentMerger";

pub struct SamAlignmentMerger {
    pub base: RefCell<AbstractAlignmentMerger>,
    alignment: Vec<String>,
    read1: Vec<String>,
    read2: Vec<String>,
    io: AlignmentIo,
    required: Vec<String>,
    max_gaps: i32,
    filter: OverclippedReadFilter,
    selection: RefCell<Box<dyn PrimaryAlignmentSelectionStrategy>>,
    forceSort: bool,
}
impl SamAlignmentMerger {
    pub fn new(mut opts: MergeBamAlignment, pg: Option<SAMProgramRecord>) -> NativeResult<Self> {
        opts.unmapping = Some(UnmappingReadStrategy::DO_NOT_CHANGE);
        opts.matching_tags = Dictionary::DEFAULT_DICTIONARY_EQUAL_TAG
            .iter()
            .map(|tag| (*tag).to_owned())
            .collect();
        Self::newWithStrategy(opts, pg)
    }
    // Equivalence: EQP-SORT-USERS
    pub fn newWithStrategy(
        opts: MergeBamAlignment,
        pg: Option<SAMProgramRecord>,
    ) -> NativeResult<Self> {
        let base = AbstractAlignmentMerger::newWithStrategy(opts, pg)?;
        let cfg = &base.options;
        if cfg.aligned.is_empty() && (cfg.read1.is_empty() || cfg.read2.is_empty()) {
            return Err(argument("Either alignedSamFile or BOTH of read1AlignedSamFile and read2AlignedSamFile must be specified.".into()).into());
        }
        for file in &cfg.aligned {
            IOUtil::assertFileIsReadable(file)
                .map_err(|e| failure(e.className(), Some(e.getMessage())))?;
        }
        let value = Self {
            alignment: cfg.aligned.clone(),
            read1: cfg.read1.clone(),
            read2: cfg.read2.clone(),
            io: cfg.io.clone(),
            required: cfg.matching_tags.clone(),
            max_gaps: cfg.max_gaps,
            filter: OverclippedReadFilter::new(cfg.min_unclipped, false)
                .map_err(|e| failure(e.getClassName(), e.getMessage()))?,
            selection: RefCell::new(cfg.strategy.newInstance()),
            forceSort: false,
            base: RefCell::new(base),
        };
        // The list is never null in Java, but empty with separate files for the two ends.
        log(CLASS).info([format!(
            "Processing SAM file(s): [{}]",
            value.alignment.join(", ")
        )]);
        Ok(value)
    }
    pub fn mergeAlignment(&mut self) -> NativeResult<()> {
        let run = |this: &Self| {
            this.base
                .borrow_mut()
                .mergeAlignment(this, this.selection.borrow_mut().as_mut())
        };
        match run(self) {
            Err(e) if exceptions::is_instance(e.as_ref(), "java.lang.IllegalStateException") => {
                let log = log(CLASS);
                if !self.base.get_mut().inputIsRegularFile {
                    log.error(["Input is not regular file, cannot sort and restart. Please queryname sort the input prior to piping it in."]);
                    return Err(e);
                }
                log.warn([
                    "Exception merging bam alignment - attempting to sort aligned reads and try again: ",
                    &message(e.as_ref()),
                ]);
                self.forceSort = true;
                self.base.get_mut().resetRefSeqFileWalker()?;
                run(self)
            }
            result => result,
        }
    }
    pub fn getForceSort(&self) -> bool {
        self.forceSort
    }
}
struct SortedAlignment(QuerySorter);
impl SortedAlignment {
    fn close(&mut self) {
        self.0.cleanup();
    }
}
impl AlignmentProvider for SamAlignmentMerger {
    fn getDictionaryForMergedBam(&self, aligned: &Dictionary) -> NativeResult<Dictionary> {
        let path = self
            .io
            .reference
            .as_ref()
            .ok_or_else(|| exceptions::error("picard.PicardException", "Missing reference"))?;
        let dict=SAMSequenceDictionaryExtractor::extractDictionary(path)?.ok_or_else(||picard(&format!("No sequence dictionary found for {}.  Use Picard's CreateSequenceDictionary to create a sequence dictionary.",IOUtil::absolutePath(path).unwrap_or_else(|_|path.clone()).display())))?;
        let tags: Vec<_> = self.required.iter().map(String::as_str).collect();
        Ok(
            Dictionary::mergeDictionariesWithWarnings(aligned, &dict, &tags, |message| {
                log("SAMSequenceDictionary").warn([message]);
            })
            .map_err(argument)?,
        )
    }
    fn getQuerynameSortedAlignedRecords<F>(
        &self,
        base: &mut AbstractAlignmentMerger,
        visit: F,
    ) -> NativeResult<()>
    where
        F: FnOnce(
            &mut AbstractAlignmentMerger,
            &mut RecordStream<'_>,
            &Dictionary,
        ) -> NativeResult<()>,
    {
        let separate = self.alignment.is_empty();
        let mut readers = vec![];
        for name in if separate {
            self.read1.iter().chain(&self.read2)
        } else {
            self.alignment.iter().chain([].iter())
        } {
            let reader = self.io.reader(name)?;
            let h = reader.getFileHeader().ok_or("Missing SAM header")?;
            if !separate
                && base.getProgramRecord().is_none()
                && let [pg] = h.getProgramRecords()
            {
                base.setProgramRecord(pg.clone())?;
            }
            readers.push(reader);
        }
        let original = readers
            .first()
            .and_then(SamReader::getSharedFileHeader)
            .ok_or("Missing SAM header")?;
        if !separate {
            let dict = original.getSequenceDictionary();
            for r in &readers {
                dict.assertSameDictionary(
                    r.getFileHeader()
                        .ok_or("Missing SAM header")?
                        .getSequenceDictionary(),
                )
                .map_err(|s| failure("java.lang.AssertionError", Some(&s)))?;
            }
        }
        let order = if separate {
            SortOrder::coordinate
        } else {
            SortOrder::queryname
        };
        let merger = SamFileHeaderMerger::fromReaders(&readers, order, false)?;
        let header = merger.sharedHeader();
        let mut stream: Box<RecordStream<'_>> = if separate {
            let (a, b) = readers.split_at_mut(self.read1.len());
            let mut iter = SeparateEndAlignmentIterator::new(&merger, a, b)?;
            if base.getProgramRecord().is_none()
                && let [pg] = iter.getHeader().getProgramRecords()
            {
                base.setProgramRecord(pg.clone())?;
            }
            Box::new(std::iter::from_fn(move || {
                iter.hasNext().then(|| iter.next())
            }))
        } else {
            Box::new(
                MergingSamRecordIterator::fromReaders(&merger, &mut readers, true)?.map(|r| Ok(r?)),
            )
        };
        let dict = if separate {
            header.getSequenceDictionary()
        } else {
            original.getSequenceDictionary()
        };
        if self.forceSort {
            let mut settings = self.io.clone();
            // The retry uses AbstractAlignmentMerger.MAX_RECORDS_IN_RAM, not the output spill limit.
            settings.max_records = Some(500000);
            let mut sorter = SortedAlignment(QuerySorter::new(header.clone(), &settings)?);
            let log = log(CLASS);
            let mut count = 0i32;
            for r in stream.by_ref() {
                sorter.0.add(r?)?;
                count = count.wrapping_add(1);
                if count > 0 && count % 1_000_000 == 0 {
                    log.info([format!("Read {count} records from alignment SAM/BAM.")]);
                }
            }
            log.info([format!(
                "Finished reading {count} total records from alignment SAM/BAM."
            )]);
            drop(stream);
            let result = sorter.0.consume(|sorted| visit(base, sorted, dict));
            sorter.close();
            result
        } else {
            visit(base, &mut *stream, dict)
        }
    }
    fn ignoreAlignment(&self, r: &Read) -> NativeResult<bool> {
        if self.max_gaps == -1 {
            return Ok(false);
        }
        let n = r
            .getCigar()?
            .getCigarElements()
            .iter()
            .filter(|e| matches!(e.getOperator(), Op::I | Op::D))
            .count();
        Ok(n as i32 > self.max_gaps)
    }
    fn isContaminant(&self, hits: &HitsForInsert) -> NativeResult<bool> {
        if hits.numHits() <= 0 {
            return Ok(false);
        }
        let index = hits.getIndexOfEarliestPrimary();
        if index < 0 {
            return Err(state(Some(
                "No primary alignment was found, despite having nonzero hits.",
            ))
            .into());
        }
        let mut filter = self.filter;
        match (hits.getFirstOfPair(index)?, hits.getSecondOfPair(index)?) {
            (Some(a), Some(b)) => Ok(filter.filterOutPair(&a.borrow(), &b.borrow())?),
            (Some(a), None) | (None, Some(a)) => Ok(filter.filterOut(&a.borrow())?),
            (None, None) => Err(state(Some(
                "Neither read1 or read2 exist for chosen primary alignment",
            ))
            .into()),
        }
    }
}

struct SuffixTrimingSamRecordIterator<'a> {
    it: MergingSamRecordIterator<'a>,
    suffix: &'static str,
}
impl<'a> SuffixTrimingSamRecordIterator<'a> {
    fn new(it: MergingSamRecordIterator<'a>, suffix: &'static str) -> Self {
        Self { it, suffix }
    }
    fn close(&mut self) {
        self.it.close();
    }
    fn hasNext(&mut self) -> NativeResult<bool> {
        Ok(self.it.tryHasNext()?)
    }
    fn next(&mut self) -> NativeResult<Option<Read>> {
        if !self.hasNext()? {
            return Ok(None);
        }
        let mut rec = self.it.nextOrError()?;
        if let Some(name) = rec
            .tryGetReadName()?
            .and_then(|s| s.strip_suffix(self.suffix))
            .map(str::to_owned)
        {
            rec.setReadName(name.as_str());
        }
        Ok(Some(rec))
    }
    #[allow(dead_code)]
    fn remove(&mut self) -> NativeResult<()> {
        self.it.remove()?;
        Ok(())
    }
}

struct SeparateEndAlignmentIterator<'a> {
    it: [SuffixTrimingSamRecordIterator<'a>; 2],
    ahead: [Option<Read>; 2],
    header: Arc<SAMFileHeader>,
}
impl<'a> SeparateEndAlignmentIterator<'a> {
    fn new<R: SamReader<'static> + 'a>(
        m: &'a SamFileHeaderMerger,
        a: &'a mut [R],
        b: &'a mut [R],
    ) -> NativeResult<Self> {
        let mut r1 = SuffixTrimingSamRecordIterator::new(
            MergingSamRecordIterator::fromReaders(m, a, true)?,
            "/1",
        );
        let mut r2 = SuffixTrimingSamRecordIterator::new(
            MergingSamRecordIterator::fromReaders(m, b, true)?,
            "/2",
        );
        let ahead = [r1.next()?, r2.next()?];
        Ok(Self {
            it: [r1, r2],
            ahead,
            header: m.sharedHeader(),
        })
    }
    fn close(&mut self) {
        for i in &mut self.it {
            i.close();
        }
    }
    fn hasNext(&self) -> bool {
        self.ahead.iter().any(Option::is_some)
    }
    fn next(&mut self) -> NativeResult<Read> {
        let i = match &self.ahead {
            [Some(a), Some(b)] => usize::from(
                a.tryGetReadName()?
                    .unwrap_or_default()
                    .encode_utf16()
                    .cmp(b.tryGetReadName()?.unwrap_or_default().encode_utf16())
                    .is_gt(),
            ),
            [Some(_), None] => 0,
            _ => 1,
        };
        let mut r = self.ahead[i]
            .take()
            .ok_or_else(|| failure("java.util.NoSuchElementException", None))?;
        self.ahead[i] = self.it[i].next()?;
        Self::setPairFlags(&mut r, i == 0);
        Ok(r)
    }
    #[allow(dead_code)]
    fn remove(&self) -> NativeResult<()> {
        Err(failure(
            "java.lang.UnsupportedOperationException",
            Some("remove() not supported"),
        )
        .into())
    }
    fn getHeader(&self) -> &SAMFileHeader {
        &self.header
    }
    fn setPairFlags(rec: &mut Read, first: bool) {
        rec.setReadPairedFlag(true);
        rec.setFirstOfPairFlag(first);
        rec.setSecondOfPairFlag(!first);
    }
}
impl Drop for SeparateEndAlignmentIterator<'_> {
    fn drop(&mut self) {
        self.close();
    }
}
