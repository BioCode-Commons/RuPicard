//! Merge alignments, translating sequence, read group and program identifiers.
use crate::helpers::hts_records::AlignmentIo;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{
    MergingSamRecordIterator, QueryInterval, SAMFileWriter, SAMFileWriterFactory, SAMWriterError,
    SamFileHeaderMerger, SamMergeError, SamReader, SortOrder,
    util::{IOUtil, IOUtilError, IntervalList},
};
use rupicard_jdk::java::lang::throwable::JavaException;

pub struct MergeSamFiles<'a> {
    pub sort_order: &'a str,
    pub assume_sorted: bool,
    pub merge_sequence_dictionaries: bool,
    pub use_threading: bool,
    pub comments: &'a [String],
    pub intervals: Option<&'a str>,
}

#[allow(non_snake_case)]
impl MergeSamFiles<'_> {
    pub fn doWork(&self, inputs: &[String], output: &str, io: &AlignmentIo) -> NativeResult<()> {
        let order = SortOrder::valueOf(self.sort_order)?;
        self.customCommandLineValidation(io.index, order)?;
        let intervals = self
            .intervals
            .map(IntervalList::fromFile)
            .transpose()?
            .map(|list| list.uniqued())
            .transpose()?;
        let path_error = |e: &IOUtilError| JavaException {
            class: e.className(),
            message: Some(e.getMessage().into()),
        };
        let paths = IOUtil::getPaths(inputs).map_err(|e| path_error(&e))?;
        let mut readers = Vec::with_capacity(paths.len());
        let mut matched = true;
        for path in &paths {
            IOUtil::assertFileIsReadable(path)?;
            let reader = io.reader(path.to_str().ok_or("Invalid input path")?)?;
            if intervals.is_some() && !reader.hasIndex() {
                return Err(JavaException {
                    class: crate::picard::picard_exception::CLASS,
                    message: Some(
                        format!(
                            "Merging with interval but file is not indexed: {}",
                            path.display()
                        )
                        .into(),
                    ),
                }
                .into());
            }
            matched &= reader
                .getFileHeader()
                .ok_or("Missing SAM header")?
                .getSortOrder()
                == order;
            readers.push(reader);
        }
        for path in &paths {
            io.check_conversion(path.to_str().ok_or("Invalid input path")?, output)
                .map_err(|e| match e.downcast_ref::<IOUtilError>() {
                    Some(cause) => Box::new(path_error(cause)) as Box<dyn std::error::Error>,
                    None => e,
                })?;
        }
        let presorted =
            matched || order == SortOrder::unsorted || self.assume_sorted || intervals.is_some();
        let merge_order = if presorted {
            order
        } else {
            SortOrder::unsorted
        };
        // HTSJDK exposes the exception class separately from its message.
        // Preserve both for uncaught failures, leaving validation text alone.
        let merge_error = |e: SamMergeError| JavaException {
            class: e.className(),
            message: e.getMessage().map(Into::into),
        };
        let write_error = |e: SAMWriterError| JavaException {
            class: e.className(),
            message: e.getMessage().map(Into::into),
        };
        let merger = SamFileHeaderMerger::fromReaders(
            &readers,
            merge_order,
            self.merge_sequence_dictionaries,
        )
        .map_err(merge_error)?;
        let mut records = if let Some(list) = intervals {
            // The indexed branch of SamRecordIntervalIteratorFactory calls
            // queryOverlapping directly. Keep the reader's fallible iterator
            // so the merge can propagate I/O errors without buffering records.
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
            MergingSamRecordIterator::new(&merger, streams, true).map_err(merge_error)?
        } else {
            MergingSamRecordIterator::fromReaders(&merger, &mut readers, self.assume_sorted)
                .map_err(merge_error)?
        };
        let mut header = merger.getMergedHeader().tryClone()?;
        for comment in self.comments {
            header.addComment(comment);
        }
        header.setSortOrder(order);
        let mut writer: Box<dyn SAMFileWriter> = if self.use_threading {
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
            Box::new(
                factory
                    .makeWriter(header, presorted, output, io.reference.as_deref())
                    .map_err(write_error)?,
            )
        } else {
            // The synchronous path also returns native I/O errors. Convert
            // only typed HTSJDK failures, as for addAlignment and close.
            io.writer(header, presorted, output).map_err(|e| {
                match e.downcast::<SAMWriterError>() {
                    Ok(cause) => Box::new(write_error(*cause)) as Box<dyn std::error::Error>,
                    Err(other) => other,
                }
            })?
        };
        while let Some(record) = records.nextRecord().map_err(merge_error)? {
            writer.addAlignment(record).map_err(write_error)?;
        }
        records.close();
        drop(records);
        drop(readers);
        writer.close().map_err(write_error)?;
        Ok(())
    }
    pub fn customCommandLineValidation(
        &self,
        create_index: bool,
        order: SortOrder,
    ) -> NativeResult<()> {
        if create_index && order != SortOrder::coordinate {
            return Err("Can't CREATE_INDEX unless SORT_ORDER is coordinate".into());
        }
        Ok(())
    }
}
