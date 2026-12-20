//! RuHTSJDK locus log forwarding and indexed BGZF output for fingerprints.
//! The warning adapter follows the analysis package's private WGS adapter.
use crate::helpers::hts_vcf::unmapped;
use crate::picard::picard_exception::throwable;
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMSequenceDictionary,
        util::{BlockCompressedFilePointerUtil as Pointer, BlockCompressedStreamConstants as Bgzf},
    },
    tribble::{
        index::{
            Index, IndexCreator,
            tabix::{TabixFormat, TabixIndexCreator},
        },
        util::LittleEndianOutputStream,
    },
    variant::{
        variantcontext::{
            VariantContext,
            writer::{VCFWriter, VariantContextWriter},
        },
        vcf::VCFHeader,
    },
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime::{self, Level};
use rupicard_spi::{bgzf, bytes};
use std::fs::File;

// The iterator itself can warn on construction and at its first capped
// position. Keep the message and let HTSJDK in the JVM timestamp and filter it.
use ruhtsjdk::htsjdk::samtools::util::{Log, LogStream};
use std::{
    io::{self, Write},
    sync::mpsc,
};

struct Warnings(mpsc::Sender<Vec<u8>>);
impl Write for Warnings {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.0
            .send(bytes.to_vec())
            .map_err(|_| io::ErrorKind::BrokenPipe)?;
        Ok(bytes.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

pub(crate) struct LocusLog {
    old: LogStream,
    queue: mpsc::Receiver<Vec<u8>>,
}
impl LocusLog {
    pub fn new() -> Self {
        let old = Log::getGlobalPrintStream();
        let (sender, queue) = mpsc::channel();
        Log::setGlobalPrintStream(LogStream::new(Warnings(sender)));
        Self { old, queue }
    }
    pub fn replay<T: Transport>(&self, ch: &mut Channel<T>) -> Result<(), Fault> {
        for bytes in self.queue.try_iter() {
            let line = String::from_utf8_lossy(&bytes);
            let mut fields = line.trim_end_matches('\n').splitn(4, '\t');
            if let (Some("WARNING"), Some(_), Some("AbstractLocusIterator"), Some(msg)) =
                (fields.next(), fields.next(), fields.next(), fields.next())
            {
                runtime::log(
                    ch,
                    "htsjdk.samtools.util.AbstractLocusIterator",
                    Level::Warning,
                    None,
                    &[Value::str(msg)],
                )?;
            } else {
                return Err(Fault::Internal(format!("unexpected locus log: {line}")));
            }
        }
        Ok(())
    }
}
impl Drop for LocusLog {
    fn drop(&mut self) {
        Log::setGlobalPrintStream(self.old.clone());
    }
}

/// Like hts_vcf2::output, probe Files.newOutputStream only on failure.
/// The index is opened separately, after the data stream has closed.
fn create<T: Transport>(ch: &mut Channel<T>, path: &str, message: String) -> Result<File, Fault> {
    File::create(path).map_err(|e| {
        match bytes::write_text(ch, bytes::Write::BufferedWriter, &JavaString::of(path), &[]) {
            Err(Fault::Thrown(cause)) => throwable(
                ch,
                "htsjdk.samtools.util.RuntimeIOException",
                Some(&JavaString::of(&message)),
                Some(&cause),
            ),
            Err(f) => f,
            Ok(()) => unmapped(e),
        }
    })
}

const BLOCK: usize = Bgzf::DEFAULT_UNCOMPRESSED_BLOCK_SIZE;

/// The position after close is the end of the last data block, before
/// the terminator. Keep actual compressed offsets for Tabix.
fn compress<T: Transport>(
    ch: &mut Channel<T>,
    mut out: File,
    level: i32,
    raw: &[u8],
) -> Result<Vec<i64>, Fault> {
    let mut stream = bgzf::Stream::open(ch, level)?;
    let mut offsets = vec![0];
    let mut position = 0;
    for block in raw.chunks(BLOCK) {
        let data = stream.compress(ch, block)?;
        out.write_all(data).map_err(unmapped)?;
        position += data.len() as i64;
        offsets.push(position);
    }
    stream.close(ch)?;
    out.write_all(&Bgzf::EMPTY_GZIP_BLOCK).map_err(unmapped)?;
    out.flush().map_err(unmapped)?;
    Ok(offsets)
}

/// HaplotypeMap materializes all variants before adding the first one.
/// Stage the encoded records with their byte positions. On reference
/// validation failure, try-with-resources still closes a header-only
/// VCF and creates its empty Tabix index.
pub(crate) struct HaplotypeVcf {
    path: String,
    out: File,
    level: i32,
}
impl HaplotypeVcf {
    pub fn open<T: Transport>(
        ch: &mut Channel<T>,
        output: &JavaString,
        level: i32,
    ) -> Result<Self, Fault> {
        let path = output.to_string_lossy();
        let out = create(ch, &path, format!("File not found: {path}"))?;
        Ok(Self { path, out, level })
    }

    pub fn write<T: Transport>(
        self,
        ch: &mut Channel<T>,
        header: &VCFHeader,
        dictionary: Option<&SAMSequenceDictionary>,
        records: &[VariantContext],
    ) -> Result<(), Fault> {
        let mut raw = Vec::new();
        let mut writer =
            VCFWriter::new(None, &mut raw, None, false, false, false, false).map_err(unmapped)?;
        writer.writeHeader(header).map_err(unmapped)?;
        let mut positions = Vec::with_capacity(records.len());
        for record in records {
            positions.push(writer.getPosition() as usize);
            writer.add(record.clone()).map_err(unmapped)?;
        }
        writer.close().map_err(unmapped)?;
        drop(writer);
        let offsets = compress(ch, self.out, self.level, &raw)?;
        let mut creator = TabixIndexCreator::withDictionary(dictionary, TabixFormat::VCF);
        for (record, start) in records.iter().zip(positions) {
            let ptr = Pointer::makeFilePointer(offsets[start / BLOCK], (start % BLOCK) as i32)
                .map_err(Fault::Internal)?;
            creator.addFeature(record, ptr).map_err(unmapped)?;
        }
        let end = Pointer::makeFilePointerAtStart(offsets[raw.len().div_ceil(BLOCK)])
            .map_err(Fault::Internal)?;
        let index = creator.finalizeIndex(end).map_err(unmapped)?;
        let out = create(
            ch,
            &format!("{}.tbi", self.path),
            format!("Unable to close index for {}", self.path),
        )?;
        raw.clear();
        index
            .write(&mut LittleEndianOutputStream::new(&mut raw))
            .map_err(unmapped)?;
        compress(ch, out, self.level, &raw)?;
        Ok(())
    }
}
