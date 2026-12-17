//! Adapter for the pinned RuHTSJDK writer. Its DeflaterFactory is a unit
//! struct fixed to libdeflate, so use its public SAMWriterSink hook to get
//! the raw bytes from its codecs. Only complete blocks cross to HTSJDK's
//! deflater factory. Resolve each index span after its final member and
//! drain before reporting progress.
use ruhtsjdk::htsjdk::samtools::{
    BAMFileWriter, BAMIndexer, BAMRecordCodec, SAMFileHeader, SAMFileWriterImpl, SAMRecord,
    SAMRecordError, SAMWriterError, SAMWriterSink, SortOrder,
    util::{
        BinaryCodec, BlockCompressedFilePointerUtil as Pointer,
        BlockCompressedStreamConstants as Bgzf, SortingCollection,
    },
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_spi::bgzf;
use std::{cell::OnceCell, io::Write, path::Path, rc::Rc, sync::Arc};

use super::{
    hts_bamtime::IndexQueue,
    hts_records::{self as hts, Blocks},
};
use crate::picard::cmdline::command_line_program::CommonArguments;

const BLOCK: usize = Bgzf::DEFAULT_UNCOMPRESSED_BLOCK_SIZE;

// The presorted writer calls writeHeaderRecord and writeAlignment
// synchronously. Hold at most the pending block plus the current record.
struct Encoder {
    filename: String,
    header: Arc<SAMFileHeader>,
    codec: BAMRecordCodec<'static>,
    raw: Vec<u8>,
}

impl SAMWriterSink for Encoder {
    fn writeHeader(&mut self, text: &str) -> Result<(), SAMWriterError> {
        BAMFileWriter::writeBinaryHeaderWithText(
            &mut BinaryCodec::fromOutputStream(&mut self.raw),
            &self.header,
            text,
        )
    }

    fn writeAlignment(&mut self, record: &mut SAMRecord) -> Result<(), SAMWriterError> {
        Ok(self.codec.encodeTo(record, &mut self.raw)?)
    }

    fn getFilename(&self) -> Option<&str> {
        Some(&self.filename)
    }

    fn finish(&mut self) -> Result<(), SAMWriterError> {
        Ok(())
    }
}

// SAMFileWriterImpl drains a sorter inside close(), where its sink has
// no access to the service channel. Drive the same library collection
// here so each sorted record reaches the compressor and index in order.
// This also bounds the raw byte buffer when records spill to disk.
type Compare = Box<dyn Fn(&SAMRecord, &SAMRecord) -> i32>;
struct Sort {
    records: SortingCollection<SAMRecord, BAMRecordCodec<'static>, Compare>,
    error: Rc<OnceCell<SAMRecordError>>,
}

impl Sort {
    fn new(
        header: Arc<SAMFileHeader>,
        limit: i32,
        directory: Option<&Path>,
    ) -> Result<Option<Self>, SAMWriterError> {
        let Some(comparator) = header.getSortOrder().getComparatorInstance() else {
            // Unsorted emits immediately. Leave unknown to the library writer.
            return Ok(None);
        };
        let error = Rc::new(OnceCell::new());
        let saved = error.clone();
        let compare: Compare = Box::new(move |left, right| {
            if saved.get().is_some() {
                return 0;
            }
            comparator.compare(left, right).unwrap_or_else(|e| {
                let _ = saved.set(e);
                0
            })
        });
        let codec = BAMRecordCodec::new(header);
        let records = match directory {
            Some(path) => SortingCollection::newInstanceFromPaths(codec, compare, limit, [path])?,
            None => SortingCollection::newInstance(codec, compare, limit)?,
        };
        Ok(Some(Self { records, error }))
    }
}

fn checked_member(member: &[u8]) -> Result<&[u8], Fault> {
    let Some(size) = member.get(Bgzf::BLOCK_LENGTH_OFFSET..Bgzf::BLOCK_HEADER_LENGTH) else {
        return Err(Fault::Internal("short BGZF response".into()));
    };
    let n = usize::from(u16::from_le_bytes([size[0], size[1]])) + 1;
    if member.len() != n {
        return Err(Fault::Internal("wrong BGZF member size".into()));
    }
    Ok(member)
}

// The record crossing the block supplies the EFBIG diagnostic. Its
// index entry follows a successful write and precedes the next write.
fn commit(blocks: &mut Blocks, address: &mut i64, member: &[u8]) -> std::io::Result<()> {
    blocks.write_all(member)?;
    *address += member.len() as i64;
    Ok(())
}

fn write_failure<T: Transport>(
    ch: &mut Channel<T>,
    output: &str,
    e: std::io::Error,
    record: Option<&SAMRecord>,
) -> Fault {
    if e.kind() == std::io::ErrorKind::FileTooLarge
        && let Some(rec) = record
    {
        let text = match rec.toString() {
            Ok(text) => text,
            Err(e) => {
                return hts::exception(ch, e.className(), e.getMessageOrNull().map(str::to_owned));
            }
        };
        let cause = hts::binary_error(ch, e.into(), output);
        return hts::index_failure(
            ch,
            &format!("Exception when processing alignment for BAM index {text}"),
            cause,
        );
    }
    hts::binary_error(ch, e.into(), output)
}

pub(super) struct Bam {
    sort: Option<Sort>,
    writer: SAMFileWriterImpl<Encoder>,
    stream: Option<bgzf::Stream>,
    blocks: Blocks,
    address: i64,
    lanes: u8,
    index: Option<BAMIndexer<'static>>,
    waiting: IndexQueue,
    merge_lanes: u8,
    limit_hit: bool,
}

impl Bam {
    pub(super) fn open<T: Transport>(
        ch: &mut Channel<T>,
        header: Arc<SAMFileHeader>,
        output: &str,
        opts: &CommonArguments,
        blocks: Blocks,
        presorted: bool,
        directory: Option<&Path>,
    ) -> Result<Self, Fault> {
        let stream = bgzf::Stream::open(ch, opts.compression_level)?;
        let writer = SAMFileWriterImpl::withSink(Encoder {
            filename: output.to_owned(),
            header: header.clone(),
            codec: BAMRecordCodec::new(None),
            raw: Vec::with_capacity(BLOCK),
        });
        let order = header.getSortOrder();
        let mut bam = Self {
            sort: None,
            writer,
            stream: Some(stream),
            blocks,
            address: 0,
            lanes: 0,
            index: None,
            waiting: IndexQueue::default(),
            limit_hit: false,
            merge_lanes: if !presorted && opts.validation_stringency != "LENIENT" {
                hts::threads().saturating_sub(2)
            } else {
                0
            },
        };
        let setup = (|| {
            if !presorted {
                let limit = opts
                    .max_records_in_ram
                    .unwrap_or_else(SAMFileWriterImpl::getDefaultMaxRecordsInRam);
                bam.sort = Sort::new(header.clone(), limit, directory)
                    .map_err(|e| hts::write_error(ch, e, output))?;
            }
            bam.writer
                .setSortOrder(order, presorted || bam.sort.is_some())
                .and_then(|()| bam.writer.setSharedHeader(header))
                .map_err(|e| hts::write_error(ch, e, output))?;
            if bam.sort.is_some() {
                bam.writer
                    .setSortOrderChecking(false)
                    .map_err(|e| hts::write_error(ch, e, output))?;
            }
            bam.drain(ch, output, None, false)?;
            if opts.create_index && order == SortOrder::coordinate {
                let path = Path::new(output).with_extension("bai");
                let header = bam
                    .writer
                    .getFileHeader()
                    .ok_or_else(|| Fault::Internal("missing BAM header".into()))?;
                bam.index = Some(BAMIndexer::fromFile(path, header).map_err(|e| {
                    hts::exception(ch, e.getClassName(), e.getMessage().map(str::to_owned))
                })?);
            }
            Ok(())
        })();
        if let Err(error) = setup {
            bam.release(ch)?;
            // As for an abandoned copy, do not flush unfinished output on drop.
            std::mem::forget(bam);
            return Err(error);
        }
        Ok(bam)
    }

    // Opt in only inside an effect-free traversal. Oversized references may
    // produce a warning in BAMRecordCodec before the next writer call.
    pub(super) fn enable_pipeline(&mut self, lanes: u8) {
        use ruhtsjdk::htsjdk::samtools::GenomicIndexUtil;
        if self.sort.is_none()
            && self
                .writer
                .getWriter()
                .header
                .getSequenceDictionary()
                .getSequences()
                .iter()
                .all(|seq| seq.getSequenceLength() <= GenomicIndexUtil::BIN_GENOMIC_SPAN)
        {
            self.lanes = lanes;
        }
    }

    fn drain<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        output: &str,
        indexed_record: Option<&SAMRecord>,
        finish: bool,
    ) -> Result<(), Fault> {
        let raw = &mut self.writer.getWriter().raw;
        let len = if finish {
            raw.len()
        } else {
            raw.len() / BLOCK * BLOCK
        };
        if len == 0 {
            return Ok(());
        }
        let stream = self
            .stream
            .as_mut()
            .ok_or_else(|| Fault::Internal("BGZF stream closed".into()))?;
        // A failed write or worker result poisons the queue. The surrounding
        // scope must discard later results, never retry a partially written block.
        let lanes = std::mem::take(&mut self.lanes);
        for block in raw[..len].chunks(BLOCK) {
            let member = if lanes == 0 || self.address == 0 {
                stream.compress(ch, block)?
            } else if let Some(member) = stream.exchange(ch, lanes, block)? {
                member
            } else {
                continue;
            };
            commit(&mut self.blocks, &mut self.address, checked_member(member)?).map_err(|e| {
                self.limit_hit = lanes != 0 && e.kind() == std::io::ErrorKind::FileTooLarge;
                write_failure(
                    ch,
                    output,
                    e,
                    indexed_record.or_else(|| self.waiting.crossing()),
                )
            })?;
            if let Some(index) = &mut self.index
                && self.waiting.crossing().is_some()
            {
                self.waiting.committed(ch, index, self.address)?;
            }
        }
        self.lanes = lanes;
        raw.drain(..len);
        Ok(())
    }

    pub(super) fn sync<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        output: &str,
    ) -> Result<(), Fault> {
        let lanes = std::mem::take(&mut self.lanes);
        if lanes != 0 {
            let stream = self
                .stream
                .as_mut()
                .ok_or_else(|| Fault::Internal("BGZF stream closed".into()))?;
            while let Some(member) = stream.take(ch)? {
                commit(&mut self.blocks, &mut self.address, checked_member(member)?).map_err(
                    |e| {
                        self.limit_hit = e.kind() == std::io::ErrorKind::FileTooLarge;
                        write_failure(ch, output, e, self.waiting.crossing())
                    },
                )?;
                if let Some(index) = &mut self.index
                    && self.waiting.crossing().is_some()
                {
                    self.waiting.committed(ch, index, self.address)?;
                }
            }
            self.lanes = lanes;
        }
        Ok(())
    }

    pub(super) fn end_pipeline<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        output: &str,
    ) -> Result<(), Fault> {
        self.sync(ch, output)?;
        self.lanes = 0;
        Ok(())
    }

    fn pointer(&mut self) -> Result<i64, Fault> {
        Pointer::makeFilePointer(self.address, self.writer.getWriter().raw.len() as i32)
            .map_err(Fault::Internal)
    }

    pub(super) fn shared_header(&self) -> Option<Arc<SAMFileHeader>> {
        self.writer.getSharedHeader()
    }

    pub(super) fn set_sort_order_checking(&mut self, check: bool) -> Result<(), SAMWriterError> {
        self.writer.setSortOrderChecking(check)
    }

    // Sorting and deferred indexing retain the record. Take ownership
    // so neither requires a deep clone of an alignment and its tags.
    pub(super) fn add_owned<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        mut rec: SAMRecord,
        output: &str,
    ) -> Result<(), Fault> {
        if let Some(sort) = &mut self.sort {
            rec.setHeaderStrict(self.writer.getWriter().header.clone())
                .map_err(|e| hts::write_error(ch, e.into(), output))?;
            let result = sort.records.add(rec);
            if let Some(e) = sort.error.get() {
                return Err(hts::write_error(ch, e.clone().into(), output));
            }
            return result.map_err(|e| hts::write_error(ch, e.into(), output));
        }
        if self.index.is_none() || self.lanes == 0 || self.address == 0 {
            return self.add(ch, &mut rec, output);
        }
        let idle = self.waiting.crossing().is_none();
        let start = if idle { self.pointer()? } else { 0 };
        self.writer
            .addAlignmentMut(&mut rec)
            .map_err(|e| hts::write_error(ch, e, output))?;
        let len = self.writer.getWriter().raw.len();
        if idle && len < BLOCK {
            let stop = self.pointer()?;
            return IndexQueue::process(
                ch,
                self.index.as_mut().expect("indexed output"),
                &mut rec,
                start,
                stop,
            );
        }
        self.waiting.push(start, len, rec);
        self.drain(ch, output, None, false)
    }

    pub(super) fn add<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        rec: &mut SAMRecord,
        output: &str,
    ) -> Result<(), Fault> {
        if let Some(sort) = &mut self.sort {
            rec.setHeaderStrict(self.writer.getWriter().header.clone())
                .map_err(|e| hts::write_error(ch, e.into(), output))?;
            let result = sort.records.add(rec.clone());
            if let Some(e) = sort.error.get() {
                return Err(hts::write_error(ch, e.clone().into(), output));
            }
            return result.map_err(|e| hts::write_error(ch, e.into(), output));
        }
        // A caller retaining its alignment can inspect its file source
        // immediately. Keep these writes and the initial block synchronous.
        if self.index.is_some() && self.lanes != 0 {
            self.sync(ch, output)?;
            let lanes = std::mem::take(&mut self.lanes);
            let result = self.add(ch, rec, output);
            self.lanes = lanes;
            return result;
        }
        let start = if self.index.is_some() {
            self.pointer()?
        } else {
            0
        };
        self.writer
            .addAlignmentMut(rec)
            .map_err(|e| hts::write_error(ch, e, output))?;
        self.drain(ch, output, self.index.is_some().then_some(rec), false)?;
        if self.index.is_some() {
            let stop = self.pointer()?;
            if let Some(index) = &mut self.index {
                IndexQueue::process(ch, index, rec, start, stop)?;
            }
        }
        Ok(())
    }

    pub(super) fn release<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<(), Fault> {
        if let Some(stream) = self.stream.take() {
            stream.release(ch)?;
        }
        Ok(())
    }

    pub(super) fn close<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        output: &str,
    ) -> Result<(), Fault> {
        if self.limit_hit {
            // MarkDuplicates closes even after a failed add. A full output
            // buffer still owes a close-time flush. Release queued members
            // without re-submitting raw bytes to an occupied compressor.
            // The caller attaches the flush failure to the original token.
            self.release(ch)?;
            return self
                .blocks
                .flush()
                .map_err(|e| hts::binary_error(ch, e.into(), output));
        }
        if let Some(mut sort) = self.sort.take() {
            self.enable_pipeline(self.merge_lanes);
            let result = (|| {
                let iter = sort
                    .records
                    .iterator()
                    .map_err(|e| hts::write_error(ch, e.into(), output))?;
                for item in iter {
                    if let Some(e) = sort.error.get() {
                        return Err(hts::write_error(ch, e.clone().into(), output));
                    }
                    let rec = item.map_err(|e| hts::write_error(ch, e.into(), output))?;
                    self.add_owned(ch, rec, output)?;
                }
                Ok(())
            })();
            let prior = self.end_pipeline(ch, output);
            let result = hts::earlier_write(ch, prior, result);
            sort.records.cleanup();
            if let Err(error) = result {
                self.release(ch)?;
                return Err(error);
            }
        }
        let result = self
            .writer
            .close()
            .map_err(|e| hts::write_error(ch, e, output))
            .and_then(|()| self.drain(ch, output, None, true));
        if let Err(error) = result {
            self.release(ch)?;
            return Err(error);
        }
        if let Some(stream) = self.stream.take() {
            stream.close(ch)?;
        }
        self.blocks
            .write_all(&Bgzf::EMPTY_GZIP_BLOCK)
            .map_err(|e| hts::write_error(ch, e.into(), output))?;
        if let Some(index) = &mut self.index {
            index.finish().map_err(|e| {
                hts::exception(ch, e.getClassName(), e.getMessage().map(str::to_owned))
            })?;
        }
        Ok(())
    }
}

/// BamFileIoUtils uses two independent compressors and then copies complete
/// members (including the original terminator) without recompressing them.
pub(crate) fn reheader<T: Transport>(
    ch: &mut Channel<T>,
    header: &SAMFileHeader,
    input: &str,
    output: &str,
    opts: &CommonArguments,
) -> Result<(), Fault> {
    use ruhtsjdk::htsjdk::samtools::{
        SamReaderFactory, StreamInflatingIndexingOutputStream,
        util::{BlockCompressedInputStream as Input, Md5CalculatingOutputStream},
    };
    use rupicard_boundary::wire::JavaString;
    use std::fs::File;
    use std::io::{self, Seek, SeekFrom};

    // HTSJDK checks writability of the *input* before checking termination.
    rupicard_spi::bytes::assert_file_is_writable(ch, &JavaString::of(input))?;
    Input::assertNonDefectivePath(input)
        .map_err(|e| hts::exception(ch, "htsjdk.samtools.SAMException", Some(e.to_string())))?;
    let original = SamReaderFactory::makeDefault()
        .getFileHeader(input)
        .map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
    if header.getSortOrder() != SortOrder::unsorted
        && header.getSortOrder() != original.getSortOrder()
    {
        return Err(hts::exception(
            ch,
            "htsjdk.samtools.SAMException",
            Some(format!(
                "Sort order of new header does not match the original file, needs to be {}",
                original.getSortOrder()
            )),
        ));
    }

    let mut file = File::create(output).map_err(|_| hts::open_error(ch, output))?;
    let copy_blocks = |ch: &mut Channel<T>, dest: &mut dyn Write| -> Result<(), Fault> {
        let mut raw = Vec::new();
        BAMFileWriter::writeBinaryHeader(&mut BinaryCodec::fromOutputStream(&mut raw), header)
            .map_err(|e| hts::write_error(ch, e, output))?;
        compress(ch, opts.compression_level, dest, &raw, |ch, e| {
            hts::write_error(ch, e.into(), output)
        })?;
        let mut copy = File::open(input).map_err(|e| hts::read_error(ch, e.into()))?;
        let (tail, pos) = header_tail(ch, input)?;
        compress(ch, opts.compression_level, dest, &tail, |ch, e| {
            hts::write_error(ch, e.into(), output)
        })?;
        copy.seek(SeekFrom::Start(pos))
            .map_err(|e| hts::read_error(ch, e.into()))?;
        io::copy(&mut copy, dest).map_err(|e| hts::write_error(ch, e.into(), output))?;
        Ok(())
    };
    let indexed = |ch: &mut Channel<T>, dest: &mut dyn Write| -> Result<(), Fault> {
        if opts.create_index {
            let mut index = StreamInflatingIndexingOutputStream::new(dest, format!("{output}.bai"))
                .map_err(|e| hts::write_error(ch, e.into(), output))?;
            copy_blocks(ch, &mut index)?;
            index
                .close()
                .map_err(|e| hts::write_error(ch, e.into(), output))
        } else {
            copy_blocks(ch, dest)
        }
    };
    if opts.create_md5_file {
        let mut digest =
            Md5CalculatingOutputStream::new(file, Some(Path::new(&format!("{output}.md5"))));
        indexed(ch, &mut digest)?;
        digest
            .close()
            .map_err(|e| hts::write_error(ch, e.into(), output))
    } else {
        indexed(ch, &mut file)
    }
}

/// The first record can begin in the member containing the end of the header.
/// Return its uncompressed suffix and the address of the next complete member.
pub(crate) fn header_tail<T: Transport>(
    ch: &mut Channel<T>,
    input: &str,
) -> Result<(Vec<u8>, u64), Fault> {
    use ruhtsjdk::htsjdk::samtools::{SAMUtils, util::BlockCompressedInputStream as Input};
    use std::io::{self, Read};
    let mut raw = Vec::new();
    let offset = SAMUtils::findVirtualOffsetOfFirstRecordInBamPath(input)
        .map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage())))?;
    let mut read = || -> io::Result<u64> {
        let mut block = Input::fromFile(input)?;
        block.seek(offset)?;
        raw.resize(block.available()? as usize, 0);
        block.read_exact(&mut raw)?;
        let pos = Pointer::getBlockAddress(block.getFilePointer());
        block.close()?;
        Ok(pos as u64)
    };
    let pos = read().map_err(|e| hts::read_error(ch, e.into()))?;
    Ok((raw, pos))
}

/// Reheader and gather both start a fresh stream for a partial member.
pub(crate) fn compress<T: Transport>(
    ch: &mut Channel<T>,
    level: i32,
    dest: &mut dyn Write,
    bytes: &[u8],
    failure: impl Fn(&mut Channel<T>, std::io::Error) -> Fault,
) -> Result<(), Fault> {
    let mut stream = bgzf::Stream::open(ch, level)?;
    let result = bytes.chunks(BLOCK).try_for_each(|block| {
        dest.write_all(stream.compress(ch, block)?)
            .map_err(|e| failure(ch, e))
    });
    if let Err(error) = result {
        stream.release(ch)?;
        return Err(error);
    }
    stream.close(ch)
}
