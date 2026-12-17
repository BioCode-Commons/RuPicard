//! Adapter for the pinned RuHTSJDK writer. Its DeflaterFactory is a unit
//! struct fixed to libdeflate, so use its public SAMWriterSink hook to get
//! the raw bytes from its codecs. Only complete blocks cross to HTSJDK's
//! deflater factory. Drain before indexing the record or reporting progress.
use ruhtsjdk::htsjdk::samtools::{
    BAMFileSpan, BAMFileWriter, BAMIndexer, BAMRecordCodec, Chunk, SAMFileHeader, SAMFileSource,
    SAMFileWriterImpl, SAMRecord, SAMWriterError, SAMWriterSink, SortOrder,
    util::{
        BinaryCodec, BlockCompressedFilePointerUtil as Pointer,
        BlockCompressedStreamConstants as Bgzf,
    },
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_spi::bgzf;
use std::{io::Write, path::Path, sync::Arc};

use super::hts_records::{self as hts, Blocks};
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

pub(super) struct Bam {
    writer: SAMFileWriterImpl<Encoder>,
    stream: Option<bgzf::Stream>,
    blocks: Blocks,
    address: i64,
    index: Option<BAMIndexer<'static>>,
}

impl Bam {
    pub(super) fn open<T: Transport>(
        ch: &mut Channel<T>,
        header: Arc<SAMFileHeader>,
        output: &str,
        opts: &CommonArguments,
        blocks: Blocks,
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
            writer,
            stream: Some(stream),
            blocks,
            address: 0,
            index: None,
        };
        let setup = (|| {
            bam.writer
                .setSortOrder(order, true)
                .and_then(|()| bam.writer.setSharedHeader(header))
                .map_err(|e| hts::write_error(ch, e, output))?;
            bam.drain(ch, output, false)?;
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

    fn drain<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        output: &str,
        finish: bool,
    ) -> Result<(), Fault> {
        let raw = &mut self.writer.getWriter().raw;
        // Do not defer a completed member across addAlignment calls. Its
        // byte length and any I/O error belong to the current record.
        let batch = BLOCK;
        let len = if finish {
            raw.len()
        } else {
            raw.len() / batch * batch
        };
        if len == 0 {
            return Ok(());
        }
        let stream = self
            .stream
            .as_mut()
            .ok_or_else(|| Fault::Internal("BGZF stream closed".into()))?;
        for group in raw[..len].chunks(batch) {
            let mut bytes = stream.compress(ch, group)?;
            for _ in group.chunks(BLOCK) {
                let Some(size) = bytes.get(Bgzf::BLOCK_LENGTH_OFFSET..Bgzf::BLOCK_HEADER_LENGTH)
                else {
                    return Err(Fault::Internal("short BGZF response".into()));
                };
                let n = usize::from(u16::from_le_bytes([size[0], size[1]])) + 1;
                let Some(member) = bytes.get(..n) else {
                    return Err(Fault::Internal("truncated BGZF member".into()));
                };
                if let Err(e) = self.blocks.write_all(member) {
                    return Err(hts::write_error(ch, e.into(), output));
                }
                self.address += n as i64;
                bytes = &bytes[n..];
            }
            if !bytes.is_empty() {
                return Err(Fault::Internal("extra BGZF member".into()));
            }
        }
        raw.drain(..len);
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

    pub(super) fn add<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        rec: &mut SAMRecord,
        output: &str,
    ) -> Result<(), Fault> {
        let start = if self.index.is_some() {
            self.pointer()?
        } else {
            0
        };
        self.writer
            .addAlignmentMut(rec)
            .map_err(|e| hts::write_error(ch, e, output))?;
        self.drain(ch, output, false)?;
        if self.index.is_some() {
            let span = BAMFileSpan::fromChunk(Chunk::new(start, self.pointer()?));
            rec.setFileSource(Arc::new(SAMFileSource::new(None, Some(span))));
            if let Some(index) = &mut self.index {
                index.processAlignment(rec).map_err(|e| {
                    hts::exception(ch, e.getClassName(), e.getMessage().map(str::to_owned))
                })?;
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
        let result = self
            .writer
            .close()
            .map_err(|e| hts::write_error(ch, e, output))
            .and_then(|()| self.drain(ch, output, true));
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
        SAMUtils, SamReaderFactory, StreamInflatingIndexingOutputStream,
        util::{BlockCompressedInputStream as Input, Md5CalculatingOutputStream},
    };
    use rupicard_boundary::wire::JavaString;
    use std::fs::File;
    use std::io::{self, Read, Seek, SeekFrom};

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
        let mut compress = |ch: &mut Channel<T>, bytes: &[u8]| -> Result<(), Fault> {
            let mut stream = bgzf::Stream::open(ch, opts.compression_level)?;
            let result = bytes.chunks(BLOCK).try_for_each(|block| {
                dest.write_all(stream.compress(ch, block)?)
                    .map_err(|e| hts::write_error(ch, e.into(), output))
            });
            if let Err(error) = result {
                stream.release(ch)?;
                return Err(error);
            }
            stream.close(ch)
        };
        compress(ch, &raw)?;
        let mut copy = File::open(input).map_err(|e| hts::read_error(ch, e.into()))?;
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
        compress(ch, &raw)?;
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
