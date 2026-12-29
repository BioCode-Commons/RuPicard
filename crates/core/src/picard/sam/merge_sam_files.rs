//! Merge alignments, translating sequence, read group and program identifiers.
use crate::helpers::{
    arguments::Late,
    exceptions,
    hts_records::AlignmentIo,
    lifecycle::log,
    progress::{RecordForms, progress_logger},
};
use crate::picard::cmdline::command_line_program::{NativeResult, any_paths};
use ruhtsjdk::htsjdk::samtools::{
    MergingSamRecordIterator, QueryInterval, SAMFileWriter, SAMFileWriterFactory,
    SamFileHeaderMerger, SamReader, SortOrder,
    util::{IOUtil, IntervalList},
};
use std::path::PathBuf;

pub struct MergeSamFiles<'a> {
    pub sort_order: Late<&'a str>,
    pub assume_sorted: bool,
    pub merge_sequence_dictionaries: bool,
    pub use_threading: bool,
    pub comments: &'a [String],
    pub intervals: Option<&'a str>,
}

#[allow(non_snake_case)]
impl MergeSamFiles<'_> {
    pub fn doWork(
        &self,
        inputs: &[String],
        output: &str,
        tmp_dirs: &[PathBuf],
        io: &AlignmentIo,
    ) -> NativeResult<()> {
        let order = match &self.sort_order {
            Ok(name) => Ok(SortOrder::valueOf(name)?),
            Err(null) => Err(null.clone()),
        };
        let is_order = |other| order.as_ref().is_ok_and(|&order| order == other);
        let intervals = self
            .intervals
            .map(IntervalList::fromFile)
            .transpose()?
            .map(|list| list.uniqued())
            .transpose()?;
        let paths = any_paths(inputs)?;
        let mut readers = Vec::with_capacity(paths.len());
        let mut matched = true;
        for path in &paths {
            IOUtil::assertFileIsReadable(path)?;
            let reader = io.reader(path.to_str().ok_or("Invalid input path")?)?;
            if intervals.is_some() && !reader.hasIndex() {
                return Err(exceptions::error(
                    crate::picard::picard_exception::CLASS,
                    format!(
                        "Merging with interval but file is not indexed: {}",
                        path.display()
                    ),
                )
                .into());
            }
            let header = reader.getFileHeader().ok_or("Missing SAM header")?;
            matched &= is_order(header.getSortOrder());
            readers.push(reader);
        }
        for path in &paths {
            io.check(path.to_str().ok_or("Invalid input path")?, output)?;
        }
        let presorted =
            matched || is_order(SortOrder::unsorted) || self.assume_sorted || intervals.is_some();
        let log = log("MergeSamFiles");
        let log_sort_strategy = || {
            if presorted {
                log.info(["Input files are in same order as output so sorting to temp directory is not needed."]);
            } else {
                log.infoLazy(|| {
                    let names: Vec<_> = tmp_dirs.iter().map(|d| d.to_string_lossy()).collect();
                    let names = names.join(", ");
                    format!("Sorting input files using temp directory [{names}]")
                });
            }
        };
        // Picard queries the intervals before it logs this and merges the headers. A query borrows
        // its reader, so here the headers come first.
        if intervals.is_none() {
            log_sort_strategy();
        }
        let merge_order = if presorted {
            order.clone()?
        } else {
            SortOrder::unsorted
        };
        let merger = SamFileHeaderMerger::fromReaders(
            &readers,
            merge_order,
            self.merge_sequence_dictionaries,
        )
        .inspect_err(|_| {
            if intervals.is_some() {
                log_sort_strategy();
            }
        })?;
        let mut records = if let Some(list) = intervals {
            // The indexed branch of SamRecordIntervalIteratorFactory calls
            // queryOverlapping directly. Keep the reader's fallible iterator
            // so the merge can propagate I/O errors without buffering records.
            // Picard fills a map of readers here and merges in its order. This uses the order of
            // INPUT, which is the same for up to 10 inputs with equal identity hashes. See "Order
            // of merged records" in docs/KNOWN-CONDITIONS.md.
            let mut streams = Vec::with_capacity(readers.len());
            for reader in &mut readers {
                let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
                let queries = list
                    .getIntervals()
                    .iter()
                    .map(|iv| {
                        QueryInterval::new(
                            header.getSequenceIndex(iv.getContig()),
                            iv.getStart(),
                            iv.getEnd(),
                        )
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                streams.push((header, reader.queryOverlapping(&queries)?));
            }
            log_sort_strategy();
            log.info(["Warning: merged files from different interval lists may contain the same read in both files"]);
            MergingSamRecordIterator::new(&merger, streams, true)?
        } else {
            MergingSamRecordIterator::fromReaders(&merger, &mut readers, self.assume_sorted)?
        };
        let mut header = merger.getMergedHeader().duplicate();
        for comment in self.comments {
            header.addComment(comment);
        }
        header.setSortOrder(order?);
        let mut writer: Box<dyn SAMFileWriter> = if self.use_threading {
            io.refuse_index(&header, output, true)?;
            let mut factory = SAMFileWriterFactory::new();
            factory
                .setUseAsyncIo(true)
                .setCreateIndex(io.index)
                .setCreateMd5File(io.md5)
                .setCompressionLevel(io.compression)
                .setTempDirectory(io.tmp.as_deref());
            if let Some(n) = io.max_records {
                factory.setMaxRecordsInRam(n);
            }
            Box::new(factory.makeWriter(header, presorted, output, io.reference.as_deref())?)
        } else {
            io.writer(header, presorted, output)?
        };
        let mut progress = progress_logger("MergeSamFiles", 1_000_000, "Processed", "records");
        while let Some(record) = records.nextRecord()? {
            progress.addAndRecord(record, |record| writer.addAlignment(record))?;
        }
        log.info(["Finished reading inputs."]);
        records.close();
        drop(records);
        drop(readers);
        writer.close()?;
        Ok(())
    }
    pub fn customCommandLineValidation(
        &self,
        create_index: bool,
        order: Option<SortOrder>,
    ) -> Option<Vec<String>> {
        (create_index && order != Some(SortOrder::coordinate))
            .then(|| vec!["Can't CREATE_INDEX unless SORT_ORDER is coordinate".into()])
    }
}
