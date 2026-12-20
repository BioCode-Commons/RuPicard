//! VariantContextWriterBuilder's file sinks. Index offsets are taken before
//! each formatted row. A partial file can end inside a compressed member.
use super::{
    hts_records::{exception, write_bgzf_member},
    hts_vcf::unmapped,
    hts_vcf2,
};
use crate::picard::{cmdline::command_line_program::CommonArguments, picard_exception::throwable};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMSequenceDictionary,
        util::{BlockCompressedFilePointerUtil as Pointer, BlockCompressedStreamConstants as Bgzf},
    },
    tribble::{
        SimpleFeature,
        index::{
            Index, IndexCreator,
            tabix::{TabixFormat, TabixIndexCreator},
        },
        util::LittleEndianOutputStream,
    },
    variant::{
        variantcontext::writer::{VCFWriter, VariantContextWriter},
        vcf::VCFHeader,
    },
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    wire::JavaString,
};
use rupicard_spi::{bgzf, bytes, runtime};
use std::{
    fs::File,
    io::{self, BufWriter, Write},
};

const BLOCK: usize = Bgzf::DEFAULT_UNCOMPRESSED_BLOCK_SIZE;
const CLOSE: &str = "Unable to close index for ";
const WRITE: &str = "Unable to write the VCF object to ";

struct Blocks {
    stream: bgzf::Stream,
    pending: Vec<u8>,
    address: i64,
    level: i32,
}

impl Blocks {
    fn open<T: Transport>(ch: &mut Channel<T>, level: i32) -> Result<Self, Fault> {
        Ok(Self {
            stream: bgzf::Stream::open(ch, level)?,
            pending: Vec::with_capacity(BLOCK),
            address: 0,
            level,
        })
    }

    fn drain<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        file: &mut impl Write,
    ) -> Result<(), Fault> {
        if !self.pending.is_empty() {
            let bytes = self.stream.compress(ch, &self.pending)?;
            write_bgzf_member(file, bytes).map_err(unmapped)?;
            self.address += bytes.len() as i64;
            self.pending.clear();
        }
        Ok(())
    }

    fn write<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        file: &mut impl Write,
        mut raw: &[u8],
    ) -> Result<(), Fault> {
        while !raw.is_empty() {
            let n = (BLOCK - self.pending.len()).min(raw.len());
            self.pending.extend_from_slice(&raw[..n]);
            raw = &raw[n..];
            if self.pending.len() == BLOCK {
                self.drain(ch, file)?;
            }
        }
        Ok(())
    }

    fn position(&self) -> Result<i64, Fault> {
        Pointer::makeFilePointer(self.address, self.pending.len() as i32).map_err(unmapped)
    }

    // The terminator is not included in BlockCompressedOutputStream.getPosition().
    fn close<T: Transport>(
        mut self,
        ch: &mut Channel<T>,
        file: &mut impl Write,
    ) -> Result<i64, Fault> {
        let result = self.drain(ch, file).and_then(|()| self.position());
        self.stream.close(ch)?;
        let position = result?;
        file.write_all(&Bgzf::EMPTY_GZIP_BLOCK).map_err(unmapped)?;
        Ok(position)
    }
}

pub(crate) struct Output<'a> {
    path: &'a JavaString,
    pub(super) file: BufWriter<File>,
    blocks: Option<Blocks>,
    tabix: Option<Box<TabixIndexCreator<'static>>>,
    tribble: Option<Box<Tribble>>,
    pub(super) encoder: Option<Box<super::hts_vcf::Encoder>>,
}

pub(crate) fn output(path: &JavaString) -> Result<Output<'_>, Fault> {
    let file = File::create(path.to_string_lossy()).map_err(unmapped)?;
    Ok(Output {
        path,
        file: BufWriter::with_capacity(128 * 1024, file),
        blocks: None,
        tabix: None,
        tribble: None,
        encoder: None,
    })
}

pub(crate) fn writer<'a, T: Transport>(
    ch: &mut Channel<T>,
    path: &'a JavaString,
    opts: &CommonArguments,
    dict: Option<SAMSequenceDictionary>,
) -> Result<Output<'a>, Fault> {
    let mut out = hts_vcf2::output(ch, path)?;
    if path.to_string_lossy().ends_with(".vcf.gz") {
        out.blocks = Some(Blocks::open(ch, opts.compression_level)?);
        if opts.create_index {
            out.tabix = Some(Box::new(TabixIndexCreator::withOwnedDictionary(
                dict,
                TabixFormat::VCF,
            )));
        }
    } else if opts.create_index {
        let dict = dict.ok_or_else(|| {
            exception(
                ch,
                "java.lang.IllegalArgumentException",
                Some(
                    "A reference dictionary is required for creating Tribble indices on the fly"
                        .into(),
                ),
            )
        })?;
        out.tribble = Some(Box::new(Tribble::new(path, dict)));
    }
    Ok(out)
}

impl Output<'_> {
    pub(crate) fn header<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        header: &VCFHeader,
    ) -> Result<(), Fault> {
        self.encoder = None;
        let mut buf = Vec::new();
        {
            let mut writer = VCFWriter::new(None, &mut buf, None, false, false, true, false)
                .map_err(unmapped)?;
            writer.writeHeader(header).map_err(unmapped)?;
        }
        self.write(ch, &buf)
    }

    fn write<T: Transport>(&mut self, ch: &mut Channel<T>, bytes: &[u8]) -> Result<(), Fault> {
        if let Some(blocks) = &mut self.blocks {
            blocks.write(ch, &mut self.file, bytes)
        } else {
            if let Some(t) = &mut self.tribble {
                t.position += bytes.len() as i64;
            }
            self.file
                .write_all(bytes)
                .map_err(|e| output_error(ch, self.path, WRITE, e))
        }
    }

    pub(super) fn record<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        feature: &SimpleFeature,
        bytes: &[u8],
    ) -> Result<(), Fault> {
        self.index(ch, feature)?;
        self.write(ch, bytes)
    }

    pub(super) fn index<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        feature: &SimpleFeature,
    ) -> Result<(), Fault> {
        if let (Some(creator), Some(blocks)) = (&mut self.tabix, &self.blocks) {
            creator
                .addFeature(feature, blocks.position()?)
                .map_err(|e| {
                    let text = e.to_string();
                    if text.starts_with("Features added out of order:") {
                        exception(ch, "java.lang.IllegalArgumentException", Some(text))
                    } else if text.starts_with(
                        "Cannot invoke \"htsjdk.samtools.SAMSequenceRecord.getSequenceLength()",
                    ) {
                        exception(ch, "java.lang.NullPointerException", Some(text))
                    } else {
                        unmapped(e)
                    }
                })?;
        }
        if let Some(t) = &mut self.tribble {
            t.add(feature)?;
        }
        Ok(())
    }

    pub(crate) fn finish<T: Transport>(
        mut self,
        ch: &mut Channel<T>,
        result: Result<(), Fault>,
    ) -> Result<(), Fault> {
        // An exception before Picard calls close leaves the buffered tail unwritten.
        if let Err(error) = result {
            let _ = self.file.into_parts();
            if let Some(blocks) = self.blocks {
                blocks.stream.release(ch)?;
            }
            return Err(error);
        }
        let level = self.blocks.as_ref().map(|b| b.level);
        let position = self.blocks.map(|b| b.close(ch, &mut self.file)).transpose();
        let flush = position.and_then(|p| {
            self.file
                .flush()
                .map(|()| p)
                .map_err(|e| output_error(ch, self.path, CLOSE, e))
        });
        drop(self.file.into_parts());
        if let (Some(mut creator), Some(end), Some(level)) = (self.tabix, flush?, level) {
            let index = creator.finalizeIndex(end).map_err(unmapped)?;
            let mut raw = Vec::new();
            index
                .write(&mut LittleEndianOutputStream::new(&mut raw))
                .map_err(unmapped)?;
            let mut file = index_file(ch, self.path, ".tbi")?;
            let mut blocks = Blocks::open(ch, level)?;
            blocks.write(ch, &mut file, &raw)?;
            blocks.close(ch, &mut file)?;
        } else if let Some(t) = self.tribble {
            t.finish(ch, self.path)?;
        }
        Ok(())
    }
}

fn index_file<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
    suffix: &str,
) -> Result<File, Fault> {
    let name = format!(
        "{}{suffix}",
        runtime::file_absolute_path(ch, path)?.to_string_lossy()
    );
    File::create(&name).map_err(|e| {
        match bytes::write_text(
            ch,
            bytes::Write::BufferedWriter,
            &JavaString::of(&name),
            &[],
        ) {
            Err(f) => with_cause(ch, path, CLOSE, f),
            Ok(()) => unmapped(e),
        }
    })
}
fn output_error<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
    prefix: &str,
    error: io::Error,
) -> Fault {
    if error.kind() != io::ErrorKind::FileTooLarge {
        return unmapped(error);
    }
    let cause = throwable(
        ch,
        "java.io.IOException",
        Some(&JavaString::of("File too large")),
        None,
    );
    with_cause(ch, path, prefix, cause)
}

fn with_cause<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
    prefix: &str,
    cause: Fault,
) -> Fault {
    let uri = match runtime::hts_path_uri_string(ch, path) {
        Ok(Some(s)) => s,
        Ok(None) => return Fault::Internal("missing output URI".into()),
        Err(f) => return f,
    };
    let mut message = JavaString::of(prefix);
    message.0.extend(uri.0);
    match cause {
        Fault::Thrown(t) => throwable(
            ch,
            "htsjdk.samtools.util.RuntimeIOException",
            Some(&message),
            Some(&t),
        ),
        other => other,
    }
}

use ruhtsjdk::htsjdk::{
    samtools::util::Locatable,
    tribble::{
        index::{
            LoadedIndex, MutableIndex, interval::IntervalIndexCreator, linear::LinearIndexCreator,
        },
        util::RunningStat,
    },
};
use rupicard_boundary::value::Value;

// DynamicIndexCreator.java, FOR_SEEK_TIME. Keep both RuHTSJDK creators
// live through the last actual feature (including a failed FilterVcf row).
// The library's DynamicIndexCreator always selects interval on equality.
struct Tribble {
    linear: LinearIndexCreator,
    interval: IntervalIndexCreator,
    dictionary: SAMSequenceDictionary,
    position: i64,
    stats: RunningStat,
    longest: i32,
    bases: i64,
    last: i32,
}

fn seek_score(count: i64, bases: i64, longest: i32, width: i32) -> f64 {
    let width = f64::from(width);
    width * (count as f64 / bases as f64) * (f64::from(longest) / width).ceil()
}

impl Tribble {
    fn new(path: &JavaString, dictionary: SAMSequenceDictionary) -> Self {
        let name = path.to_string_lossy();
        Self {
            linear: LinearIndexCreator::withBinSize(&name, 2000),
            interval: IntervalIndexCreator::withFeaturesPerInterval(&name, 75),
            dictionary,
            position: 0,
            stats: RunningStat::new(),
            longest: 0,
            bases: 0,
            last: 0,
        }
    }
    fn add(&mut self, feature: &SimpleFeature) -> Result<(), Fault> {
        let start = feature.getStart();
        let delta = start.wrapping_sub(self.last);
        self.bases = self
            .bases
            .wrapping_add(i64::from(if delta >= 0 { delta } else { start }));
        self.last = start;
        self.longest = self
            .longest
            .max(feature.getEnd().wrapping_sub(start).wrapping_add(1));
        self.stats.push(f64::from(self.longest));
        self.linear
            .addFeature(feature, self.position)
            .map_err(unmapped)?;
        self.interval
            .addFeature(feature, self.position)
            .map_err(unmapped)
    }
    fn finish<T: Transport>(mut self, ch: &mut Channel<T>, path: &JavaString) -> Result<(), Fault> {
        let linear = seek_score(
            self.stats.numDataValues(),
            self.bases,
            self.longest,
            self.linear.getBinSize(),
        );
        let interval = f64::from(self.interval.getFeaturesPerInterval());
        if linear == interval {
            // Indexed plain output stays outside the seven routes until
            // HTSJDK's identity-dependent choice can be reproduced.
            return Err(Fault::Internal("unexpected Tribble score tie".into()));
        }
        let mut index = if linear < interval {
            self.linear.setIndexSequenceDictionary(&self.dictionary);
            LoadedIndex::Linear(self.linear.finalizeIndex(self.position).map_err(unmapped)?)
        } else {
            self.interval.setIndexSequenceDictionary(&self.dictionary);
            LoadedIndex::IntervalTree(
                self.interval
                    .finalizeIndex(self.position)
                    .map_err(unmapped)?,
            )
        };
        let text = runtime::format(
            ch,
            "%s\t%s\t%s\t%s",
            &[
                Value::Double(self.stats.mean().to_bits()),
                Value::Double(self.stats.standardDeviation().to_bits()),
                Value::Double(self.stats.variance().to_bits()),
                Value::Long(self.stats.numDataValues()),
            ],
        )?
        .to_string_lossy();
        let fields = [
            "FEATURE_LENGTH_MEAN",
            "FEATURE_LENGTH_STD_DEV",
            "MEAN_FEATURE_VARIANCE",
            "FEATURE_COUNT",
        ]
        .into_iter()
        .zip(text.split('\t'));
        match &mut index {
            LoadedIndex::Linear(i) => i.addProperties(fields),
            LoadedIndex::IntervalTree(i) => i.addProperties(fields),
            LoadedIndex::Tabix(_) => {
                return Err(Fault::Internal("unexpected Tabix for plain VCF".into()));
            }
        }
        let file = index_file(ch, path, ".idx")?;
        let mut stream = LittleEndianOutputStream::new(BufWriter::new(file));
        index
            .write(&mut stream)
            .and_then(|()| stream.close())
            .map_err(|e| output_error(ch, path, CLOSE, e))
    }
}

use std::io::{BufReader, Read};

/// GatherVcfs only. The first input keeps its header. In subsequent
/// inputs only the member containing the first data byte is recompressed.
/// The precheck establishes the final terminator, not the intervening bytes.
pub(crate) fn copy_blocks<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
    out: &mut File,
    first: bool,
    level: i32,
) -> Result<(), Fault> {
    use std::io::Seek;
    let file = File::open(path.to_string_lossy()).map_err(unmapped)?;
    let end = file
        .metadata()
        .map_err(unmapped)?
        .len()
        .saturating_sub(Bgzf::EMPTY_GZIP_BLOCK.len() as u64);
    let mut file = BufReader::new(file);
    if !first {
        let mut blocks = super::hts_precheck::VcfBlocks::new();
        let mut line_start = true;
        loop {
            let decoded = blocks.next(&mut file).map_err(unmapped)?;
            if decoded.is_empty() {
                return Ok(());
            }
            let first_data = decoded.iter().position(|&b| {
                let newline = matches!(b, b'\r' | b'\n');
                let data = line_start && !newline && b != b'#';
                line_start = newline;
                data
            });
            if let Some(i) = first_data {
                let mut stream = bgzf::Stream::open(ch, level)?;
                let result = stream
                    .compress(ch, &decoded[i..])
                    .and_then(|bytes| out.write_all(bytes).map_err(unmapped));
                stream.close(ch)?;
                result?;
                break;
            }
        }
    }
    let start = file.stream_position().map_err(unmapped)?;
    io::copy(&mut file.take(end.saturating_sub(start)), out).map_err(unmapped)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::seek_score;

    #[test]
    fn seek_time_tie_and_neighbors() {
        assert!(seek_score(0, 0, 0, 2000).is_nan());
        assert!(seek_score(3, 79, 1, 2000) > 75.);
        assert_eq!(seek_score(3, 80, 1, 2000), 75.);
        assert!(seek_score(3, 81, 1, 2000) < 75.);
    }

    #[test]
    fn running_span_can_create_a_tie() {
        assert!(seek_score(3, 160, 2000, 2000) < 75.);
        assert_eq!(seek_score(3, 160, 2001, 2000), 75.);
    }
}
