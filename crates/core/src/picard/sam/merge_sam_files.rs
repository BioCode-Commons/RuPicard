//! Merge alignments, translating sequence, read group and program identifiers.
use crate::helpers::hts_records::AlignmentIo;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{
    MergingSamRecordIterator, QueryInterval, SAMFileWriter, SAMFileWriterFactory,
    SamFileHeaderMerger, SamReader, SortOrder,
    util::{IOUtil, IntervalList},
};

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
        let paths = IOUtil::getPaths(inputs)?;
        let mut readers = Vec::with_capacity(paths.len());
        let mut matched = true;
        for path in &paths {
            IOUtil::assertFileIsReadable(path)?;
            let reader = io.reader(path.to_str().ok_or("Invalid input path")?)?;
            if intervals.is_some() && !reader.hasIndex() {
                return Err(format!(
                    "Merging with interval but file is not indexed: {}",
                    path.display()
                )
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
            io.check(path.to_str().ok_or("Invalid input path")?, output)?;
        }
        let presorted =
            matched || order == SortOrder::unsorted || self.assume_sorted || intervals.is_some();
        let merge_order = if presorted {
            order
        } else {
            SortOrder::unsorted
        };
        let merger = SamFileHeaderMerger::fromReaders(
            &readers,
            merge_order,
            self.merge_sequence_dictionaries,
        )?;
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
            MergingSamRecordIterator::new(&merger, streams, true)?
        } else {
            MergingSamRecordIterator::fromReaders(&merger, &mut readers, self.assume_sorted)?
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
            Box::new(factory.makeWriter(header, presorted, output, io.reference.as_deref())?)
        } else {
            io.writer(header, presorted, output)?
        };
        while let Some(record) = records.nextRecord()? {
            writer.addAlignment(record)?;
        }
        records.close();
        drop(records);
        drop(readers);
        writer.close()?;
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
